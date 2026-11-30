#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>
#include "fmt/format.h"
#include "logging/Logger.hpp"
#include "xml/XMLTag.hpp"

namespace precice {
namespace logging {
class Logger;
} // namespace logging

namespace xml {
class XMLTag; // forward declaration to resolve circular import
struct ConfigurationContext;

/// Decodes escape sequences of a given xml
std::string decodeXML(std::string_view xml);

struct TagLocation {
  int first = -1;
  int last  = -1;
};

class ConfigParser {
public:
  /// Struct holding the read tag from xml file
  struct CTag {
    std::string m_Name;
    std::string m_Prefix;
    bool        m_Used = false;
    int         lstart = -1;
    int         lend   = -1;

    using AttributePair = std::map<std::string, std::string>;
    AttributePair                      m_aAttributes;
    std::vector<std::shared_ptr<CTag>> m_aSubTags;
  };

  using CTagPtrVec = std::vector<std::shared_ptr<CTag>>;

private:
  static precice::logging::Logger _log;

  /// the content of the configuration file
  std::string _content;

  /// the hash of the last processed config
  std::string _hash;

  CTagPtrVec m_AllTags;
  CTagPtrVec m_CurrentTags;

  std::shared_ptr<precice::xml::XMLTag> m_pXmlTag;

public:
  /// Parser ctor for Callback init
  ConfigParser(std::string_view filePath, const ConfigurationContext &context, std::shared_ptr<XMLTag> pXmlTag);

  /// Parser ctor without Callbacks
  ConfigParser(std::string_view filePath);

  /// Reads the xml file
  int readXmlFile(std::string const &filePath);

  /// Reads and returns the content of the file.
  std::string readFileContent(std::string const &filePath) const;

  /// returns the hash of the processed XML file
  std::string hash() const;

  /**
   * @brief Connects the actual tags of an xml layer with the predefined tags
   * @param DefTags predefined tags
   * @param SubTags actual tags from xml file
   */
  void connectTags(const ConfigurationContext &context, std::vector<std::shared_ptr<precice::xml::XMLTag>> &DefTags, CTagPtrVec &SubTags);

  /// Callback for Start-Tag
  void OnStartElement(
      std::string_view    localname,
      std::string_view    prefix,
      CTag::AttributePair attributes,
      int                 line);

  /// Callback for End-Tag
  void OnEndElement(int line);

  /// Callback for text sections in xml file
  void OnTextSection(const std::string &ch);

  /// Proxy for error and warning messages from libxml2
  static void MessageProxy(int level, std::string_view mess, int line);
};
} // namespace xml

template <>
struct precice::fmt::formatter<::precice::xml::TagLocation> : formatter<string_view> {
  template <typename FormatContext>
  auto format(const ::precice::xml::TagLocation &v, FormatContext &ctx) const
  {
    if (v.first == v.last || v.last == -1) {
      return precice::fmt::format_to(ctx.out(), "line {}", v.first);
    } else {
      return precice::fmt::format_to(ctx.out(), "lines {}-{}", v.first, v.last);
    }
  }
};

} // namespace precice
