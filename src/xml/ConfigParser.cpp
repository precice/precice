#include <algorithm>
#include <boost/algorithm/string/split.hpp>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <libxml/SAX2.h>
#include <libxml/xmlversion.h>
#include <memory>
#include <string>
#include <unordered_set>
#include <utility>

#include "fmt/color.h"
#include "fmt/format.h"
#include "logging/LogMacros.hpp"
#include "logging/Logger.hpp"
#include "profiling/Event.hpp"
#include "utils/Hash.hpp"
#include "utils/String.hpp"
#include "xml/ConfigParser.hpp"
#include "xml/XMLTag.hpp"

namespace precice::xml {

std::string decodeXML(std::string_view xml)
{
  static const std::map<std::string_view, char> escapes{{"&lt;", '<'}, {"&gt;", '>'}, {"&amp;", '&'}, {"&quot;", '"'}, {"&apos;", '\''}};
  std::string                                   decodedXml(xml);
  while (true) {
    bool changes{false};
    for (const auto &kv : escapes) {
      auto position = decodedXml.find(kv.first);
      if (position != std::string::npos) {
        decodedXml.replace(position, kv.first.length(), 1, kv.second);
        changes = true;
      }
    }
    if (!changes) {
      break;
    }
  };
  return decodedXml;
}

/// class that allows passing the parser context as user data
struct UserData {
  ConfigParser  *parser = nullptr;
  xmlParserCtxt *ctxt   = nullptr;

  int getLine()
  {
    return xmlSAX2GetLineNumber(ctxt);
  }

  size_t getBytePos()
  {
    unsigned long bytePos;
#if LIBXML_VERSION >= 21500
    xmlCtxtGetInputPosition(ctxt, 0, nullptr, nullptr, nullptr, &bytePos);
#else
    // see implementation of xmlByteConsumed which is marked deprecated
    bytePos = std::distance(ctxt->input->base, ctxt->input->cur);
#endif
    return static_cast<size_t>(bytePos);
  }
};

int ConfigParser::findTagStart(size_t bytePos, int line)
{
  // Note: the parser will complain about < in attribute values.
  while (bytePos > 0) {
    if (_content[bytePos] == '<') {
      return line;
    }
    if (_content[bytePos] == '\n') {
      --line;
    }
    --bytePos;
  }
  return line;
}

// ------------------------- Callback functions for libxml2  -------------------------

void OnStartElementNs(
    void           *ctx,
    const xmlChar  *localname,
    const xmlChar  *prefix,
    const xmlChar  *URI,
    int             nb_namespaces,
    const xmlChar **namespaces,
    int             nb_attributes,
    int             nb_defaulted,
    const xmlChar **attributes)
{
  ConfigParser::CTag::AttributePair attributesMap;
  unsigned int                      index = 0;
  for (int indexAttribute = 0; indexAttribute < nb_attributes; ++indexAttribute, index += 5) {
    std::string attributeName(reinterpret_cast<const char *>(attributes[index]));

    auto             valueBegin = reinterpret_cast<const char *>(attributes[index + 3]);
    auto             valueEnd   = reinterpret_cast<const char *>(attributes[index + 4]);
    std::string_view value(valueBegin,
                           valueEnd - valueBegin);

    attributesMap[attributeName] = decodeXML(value);
  }

  std::string_view sPrefix(prefix == nullptr ? "" : reinterpret_cast<const char *>(prefix));

  auto pud = static_cast<UserData *>(ctx);

  int last  = pud->getLine();
  int first = pud->parser->findTagStart(pud->getBytePos(), last);
  pud->parser->OnStartElement(reinterpret_cast<const char *>(localname), sPrefix, attributesMap, first, last);
}

void OnEndElementNs(
    void          *ctx,
    const xmlChar *localname,
    const xmlChar *prefix,
    const xmlChar *URI)
{
  auto pud = static_cast<UserData *>(ctx);
  pud->parser->OnEndElement(pud->getLine());
}

void OnCharacters(void *ctx, const xmlChar *ch, int len)
{
  auto pud = static_cast<UserData *>(ctx);
  pud->parser->OnTextSection(std::string(reinterpret_cast<const char *>(ch), len));
}

void OnStructuredErrorFunc(void *userData, const xmlError *error)
{
  const std::string_view message{error->message};

  // Ignore all namespace-related messages
  if (message.find("Namespace") != std::string::npos) {
    return;
  }

  auto pud = static_cast<UserData *>(userData);
  pud->parser->proxyMessage(error->level, message, pud->getLine());
}

// Required for versions before 2.12.0 of libxml
void OnStructuredErrorFunc(void *userData, xmlError *error)
{
  OnStructuredErrorFunc(userData, static_cast<const xmlError *>(error));
}

void OnErrorFunc(void *userData, const char *error, ...)
{
  auto pud = static_cast<UserData *>(userData);
  pud->parser->proxyMessage(XML_ERR_ERROR, error, pud->getLine());
}

void OnFatalErrorFunc(void *userData, const char *error, ...)
{
  auto pud = static_cast<UserData *>(userData);
  pud->parser->proxyMessage(XML_ERR_FATAL, error, pud->getLine());
}

// ------------------------- ConfigParser implementation  -------------------------

precice::logging::Logger ConfigParser::_log("xml::XMLParser");

ConfigParser::ConfigParser(std::string_view filePath, const ConfigurationContext &context, std::shared_ptr<precice::xml::XMLTag> pXmlTag)
    : m_pXmlTag(std::move(pXmlTag))
{
  readXmlFile(std::string(filePath));

  std::vector<std::shared_ptr<XMLTag>> DefTags{m_pXmlTag};
  CTagPtrVec                           SubTags;
  // Initialize with the root tag, if any.
  if (not m_AllTags.empty())
    SubTags.push_back(m_AllTags[0]);

  try {
    connectTags(context, DefTags, SubTags);
  } catch (::precice::Error &) {
    throw;
  } catch (const std::exception &e) {
    PRECICE_ERROR("An unexpected exception occurred during configuration: {}.", e.what());
  }
}

ConfigParser::ConfigParser(std::string_view filePath)
{
  readXmlFile(std::string(filePath));
}

void ConfigParser::proxyMessage(int level, std::string_view mess, int line)
{
  if (!mess.empty() && mess.back() == '\n') {
    mess.remove_suffix(1);
  }
  auto message = precice::fmt::format("{}\n{}", mess, this->formatContextFor(line, line));
  switch (level) {
  case (XML_ERR_FATAL):
  case (XML_ERR_ERROR):
    PRECICE_ERROR(message);
    break;
  case (XML_ERR_WARNING):
    PRECICE_WARN(message);
    break;
  default:
    PRECICE_INFO(message);
  }
}

std::string ConfigParser::hash() const
{
  return _hash;
}

std::string ConfigParser::readFileContent(std::string const &filePath) const
{
  // We get the filesystem, preallocate a string and then read the entire file in one go.
  profiling::Event e("readConfiguration", profiling::Fundamental);

  std::ifstream ifs{filePath};
  PRECICE_CHECK(ifs, "XML parser was unable to open configuration file \"{}\"", filePath);

#ifdef _WIN32
  // On windows, the returned file_size is an upper bound. So we have to read buffered here.
  std::string content{std::istreambuf_iterator<char>(ifs), std::istreambuf_iterator<char>()};
#else
  std::error_code ec;
  auto            size = std::filesystem::file_size(filePath, ec);
  PRECICE_CHECK(!ec, "XML parser was unable to get the size of the configuration file \"{}\": {}", filePath, ec.message());

  std::string content(size, '\0');
  ifs.read(content.data(), size);
#endif

  PRECICE_CHECK(!content.empty(), "The configuration file \"{}\" is empty.", filePath);

  return content;
}

int ConfigParser::readXmlFile(std::string const &filePath)
{
  xmlSAXHandler SAXHandler;

  memset(&SAXHandler, 0, sizeof(xmlSAXHandler));

  SAXHandler.initialized    = XML_SAX2_MAGIC;
  SAXHandler.startElementNs = OnStartElementNs;
  SAXHandler.endElementNs   = OnEndElementNs;
  SAXHandler.characters     = OnCharacters;
  SAXHandler.serror         = OnStructuredErrorFunc;
  SAXHandler.error          = OnErrorFunc;
  SAXHandler.fatalError     = OnFatalErrorFunc;

  _filepath = filePath;
  _content  = readFileContent(filePath);
  _hash     = utils::preciceHash(_content);

  // Create userdata for parser first without the parser context
  UserData userdata;
  userdata.parser = this;

  // Then create the parser context with the local userdata
  auto ctxt = std::unique_ptr<xmlParserCtxt, void (*)(xmlParserCtxtPtr)>(
      xmlCreatePushParserCtxt(&SAXHandler, static_cast<void *>(&userdata),
                              _content.c_str(), _content.size(), nullptr),
      xmlFreeParserCtxt);
  PRECICE_CHECK(ctxt != nullptr, "XML parser was unable to create a push parser context for file \"{}\"", filePath);

  // Set the parser context inside the userdata
  userdata.ctxt = ctxt.get();

  // Finally parse the input
  xmlParseChunk(ctxt.get(), nullptr, 0, 1);

  return 0;
}

namespace {
struct Distance {
  std::size_t distance;
  std::string name;

  bool operator<(const Distance &other) const
  {
    return distance < other.distance;
  }
};
auto gatherCandidates(const std::vector<std::shared_ptr<XMLTag>> &DefTags, std::string_view prefix)
{
  bool validPrefix = std::any_of(DefTags.begin(), DefTags.end(), [prefix](const auto &tag) { return tag->getNamespace() == prefix; });

  std::set<std::string> entries;
  for (const auto &tag : DefTags) {
    if (!validPrefix || (tag->getNamespace() == prefix)) {
      entries.insert(tag->getFullName());
    }
  }
  return entries;
}
} // namespace

void ConfigParser::connectTags(const ConfigurationContext &context, std::vector<std::shared_ptr<XMLTag>> &DefTags, CTagPtrVec &SubTags)
{
  std::unordered_set<std::string> usedTags;

  for (auto &subtag : SubTags) {
    std::string expectedName = (subtag->m_Prefix.length() ? subtag->m_Prefix + ":" : "") + subtag->m_Name;
    PRECICE_CHECK(expectedName != "solver-interface",
                  "This configuration contains the tag <solver-interface>, meaning it was created for a preCICE version prior to version 3. "
                  "Are you using the correct version of your simulation case? Has this simulation case been updated to this version of preCICE?");
    const auto tagPosition = std::find_if(
        DefTags.begin(),
        DefTags.end(),
        [expectedName](const std::shared_ptr<XMLTag> &pTag) {
          return pTag->_fullName == expectedName;
        });

    if (tagPosition == DefTags.end()) {
      // Tag not found
      auto names = gatherCandidates(DefTags, subtag->m_Prefix);

      auto matches = utils::computeMatches(expectedName, names);
      if (!matches.empty() && matches.front().distance < 3) {
        matches.erase(std::remove_if(matches.begin(), matches.end(), [](auto &m) { return m.distance > 2; }), matches.end());
        std::vector<std::string> stringMatches;
        std::transform(matches.begin(), matches.end(), std::back_inserter(stringMatches), [](auto &m) { return m.name; });
        PRECICE_ERROR("The configuration contains an unknown tag <{}>. Did you mean <{}>?\n{}", expectedName, fmt::join(stringMatches, ">,<"), subtag->location);
      } else {
        PRECICE_ERROR("The configuration contains an unknown tag <{}>. Expected tags are {}.\n{}", expectedName, fmt::join(names, ", "), subtag->location);
      }
    }

    auto pDefSubTag = *tagPosition;
    pDefSubTag->resetAttributes();

    if ((pDefSubTag->_occurrence == XMLTag::OCCUR_ONCE) || (pDefSubTag->_occurrence == XMLTag::OCCUR_NOT_OR_ONCE)) {
      PRECICE_CHECK(usedTags.count(pDefSubTag->_fullName) == 0,
                    "Tag <{}> is not allowed to occur multiple times in tag <{}>.\n{}", pDefSubTag->_fullName, subtag->m_Name, subtag->location);
      usedTags.emplace(pDefSubTag->_fullName);
    }

    pDefSubTag->_configuredNamespaces[pDefSubTag->_namespace] = true;
    pDefSubTag->readAttributes(subtag->m_aAttributes, subtag->location);
    pDefSubTag->_listener.xmlTagCallback(context, *pDefSubTag, subtag->location);
    pDefSubTag->_configured = true;

    connectTags(context, pDefSubTag->_subtags, subtag->m_aSubTags);

    pDefSubTag->areAllSubtagsConfigured(subtag->location);
    pDefSubTag->_listener.xmlEndTagCallback(context, *pDefSubTag, subtag->location);
  }
}

void ConfigParser::OnStartElement(
    std::string_view    localname,
    std::string_view    prefix,
    CTag::AttributePair attributes,
    int                 first,
    int                 last)
{
  auto pTag = std::make_shared<CTag>();

  pTag->m_Prefix        = prefix;
  pTag->m_Name          = localname;
  pTag->m_aAttributes   = std::move(attributes);
  pTag->location.first  = first;
  pTag->location.last   = last;
  pTag->location.parser = this;

  if (not m_CurrentTags.empty()) {
    auto pParentTag = m_CurrentTags.back();
    pParentTag->m_aSubTags.push_back(pTag);
  }

  m_AllTags.push_back(pTag);
  m_CurrentTags.push_back(pTag);
}

std::string ConfigParser::formatContextFor(int first, int last) const
{
  if (last == -1) {
    last = first;
  }

  // Try to resolve absolute path
  std::string path;
  try {
    path = std::filesystem::absolute(std::filesystem::path(_filepath)).string();
  } catch (const std::filesystem::filesystem_error &) {
    path = _filepath;
  }

  std::vector<std::string> lines;
  boost::split(lines, _content, [](char c) { return c == '\n'; });

  // remove an extra blank line if the content ends in a newline
  if (_content.back() == '\n') {
    lines.pop_back();
  }

  // determine context
  constexpr int context{2};
  auto          cfirst = std::max(1, first - context);
  auto          clast  = std::min(static_cast<int>(lines.size()), last + context);

  std::string message;
  auto        out = std::back_inserter(message);

  // Header
  if (first == last) {
    precice::fmt::format_to(out, "In {} on line {}:\n", path, first);
  } else {
    precice::fmt::format_to(out, "In {} on lines {} to {}:\n", path, first, last);
  }

  // Code preview
  for (int i = cfirst; i < first; ++i) {
    precice::fmt::format_to(out, "{:4} |  {}\n", i, lines.at(i - 1));
  }
  for (int i = first; i <= last; ++i) {
    precice::fmt::format_to(out, "{:4} >> {}\n", i, fmt::styled(lines.at(i - 1), fmt::fg(fmt::terminal_color::magenta)));
  }
  for (int i = last + 1; i <= clast; ++i) {
    precice::fmt::format_to(out, "{:4} |  {}\n", i, lines.at(i - 1));
  }
  message.pop_back(); // remove last newline
  return message;
}

std::string TagLocation::formatContext() const
{
  return parser->formatContextFor(first, last);
}

void ConfigParser::OnEndElement(int line)
{
  m_CurrentTags.back()->location.last = line;
  m_CurrentTags.pop_back();
}

void ConfigParser::OnTextSection(const std::string &)
{
  // This page intentionally left blank
}
} // namespace precice::xml
