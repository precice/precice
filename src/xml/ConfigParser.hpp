#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>
#include "logging/Logger.hpp"
#include "xml/TagLocation.hpp"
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

class ConfigParser {
public:
  /// Struct holding the read tag from xml file
  struct CTag {
    std::string m_Name;
    std::string m_Prefix;
    bool        m_Used = false;
    TagLocation location;

    using AttributePair = std::map<std::string, std::string>;
    AttributePair                      m_aAttributes;
    std::vector<std::shared_ptr<CTag>> m_aSubTags;
  };

  using CTagPtrVec = std::vector<std::shared_ptr<CTag>>;

private:
  static precice::logging::Logger _log;

  /// the filepath of the configuration file
  std::string _filepath;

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

  /// returns the error context marking lines first-last as error location
  std::string formatContextFor(int first, int last) const;

  /// find the starting line of the tag given the byte position of the end.
  int findTagStart(size_t bytePos, int first);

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
      int                 first,
      int                 last);

  /// Callback for End-Tag
  void OnEndElement(int line);

  /// Callback for text sections in xml file
  void OnTextSection(const std::string &ch);

  /// Proxy for error and warning messages from libxml2
  void proxyMessage(int level, std::string_view mess, int line);
};
} // namespace xml
} // namespace precice
