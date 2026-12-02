#include "MeshConfiguration.hpp"
#include <memory>

#include <sstream>
#include <stdexcept>
#include <utility>

#include "logging/LogMacros.hpp"
#include "mesh/Data.hpp"
#include "mesh/Mesh.hpp"
#include "mesh/config/DataConfiguration.hpp"
#include "utils/Helpers.hpp"
#include "utils/assertion.hpp"
#include "xml/ConfigParser.hpp"
#include "xml/XMLAttribute.hpp"

namespace precice::mesh {

MeshConfiguration::MeshConfiguration(
    xml::XMLTag         &parent,
    PtrDataConfiguration config)
    : TAG("mesh"),
      ATTR_NAME("name"),
      ATTR_DIMENSIONS("dimensions"),
      TAG_DATA("use-data"),
      ATTR_SIDE_INDEX("side"),
      _meshDimensionsMap(),
      _dataConfig(std::move(config)),
      _meshes(),
      _neededMeshes()
{
  using namespace xml;
  std::string doc;
  XMLTag      tag(*this, TAG, xml::XMLTag::OCCUR_ONCE_OR_MORE);
  doc = "Surface mesh consisting of vertices and optional connectivity information. "
        "The vertices of a mesh can carry data, "
        "configured by tags <use-data>. The mesh coordinates have to be "
        "defined by a participant (see tag <provide-mesh>).";
  tag.setDocumentation(doc);

  auto attrName = XMLAttribute<std::string>(ATTR_NAME)
                      .setDocumentation("Unique name for the mesh.");
  tag.addAttribute(attrName);

  auto attrDimensions = XMLAttribute<int>(ATTR_DIMENSIONS)
                            .setDocumentation("Spatial dimensions of mesh")
                            .setOptions({2, 3});
  tag.addAttribute(attrDimensions);

  XMLTag subtagData(*this, TAG_DATA, XMLTag::OCCUR_ARBITRARY);
  doc = "Assigns a before defined data set (see tag <data>) to the mesh.";
  subtagData.setDocumentation(doc);
  attrName.setDocumentation("Name of the data set.");
  subtagData.addAttribute(attrName);
  tag.addSubtag(subtagData);

  parent.addSubtag(tag);
}

void MeshConfiguration::xmlTagCallback(
    const xml::ConfigurationContext &context,
    xml::XMLTag                     &tag,
    xml::TagLocation                 loc)
{
  PRECICE_TRACE(tag.getName());
  if (tag.getName() == TAG) {
    std::string name       = tag.getStringAttributeValue(ATTR_NAME);
    int         dimensions = tag.getIntAttributeValue(ATTR_DIMENSIONS);
    insertMeshToMeshDimensionsMap(name, dimensions);
    PRECICE_ASSERT(dimensions != 0);
    _meshes.push_back(std::make_shared<Mesh>(name, dimensions, _meshIdManager.getFreeID()));
  } else if (tag.getName() == TAG_DATA) {
    std::string name  = tag.getStringAttributeValue(ATTR_NAME);
    bool        found = false;
    for (const DataConfiguration::ConfiguredData &data : _dataConfig->data()) {
      auto dataDimensions = getDataDimensions(_meshes.back()->getName(), data.typeName);
      auto lowerBound     = data.lowerBound;
      auto upperBound     = data.upperBound;
      lowerBound.resize(dataDimensions);
      upperBound.resize(dataDimensions);
      if (data.name == name) {
        _meshes.back()->createData(data.name, dataDimensions, _dataIDManager.getFreeID(), data.waveformDegree, lowerBound, upperBound);
        found = true;
        break;
      }
    }
    std::vector<std::string> availableData;
    for (const DataConfiguration::ConfiguredData &data : _dataConfig->data()) {
      availableData.push_back(data.name);
    }
    PRECICE_CHECK(found,
                  "Data \"{}\" used by mesh \"{}\" is not defined. "
                  "Currently defined data tags are: {}. "
                  "Please add <data:scalar name=\"{}\"/> or <data:vector name=\"{}\"/> to your configuration.",
                  name,
                  _meshes.back()->getName(),
                  fmt::join(availableData, ", "),
                  name,
                  name);
  }
}

void MeshConfiguration::xmlEndTagCallback(
    const xml::ConfigurationContext &context,
    xml::XMLTag                     &tag,
    xml::TagLocation                 loc)
{
}

const PtrDataConfiguration &MeshConfiguration::getDataConfiguration() const
{
  return _dataConfig;
}

mesh::PtrMesh MeshConfiguration::getJustInTimeMappingMesh(int dimension)
{
  return std::make_shared<mesh::Mesh>("(just-in-time mapping)", dimension, mesh::Mesh::MESH_ID_UNDEFINED, true);
}

void MeshConfiguration::addMesh(
    const mesh::PtrMesh &mesh)
{
  for (const PtrData &dataNewMesh : mesh->data()) {
    bool found = false;
    for (const DataConfiguration::ConfiguredData &data : _dataConfig->data()) {
      if (dataNewMesh->getName() == data.name && dataNewMesh->getDimensions() == getDataDimensions(mesh->getName(), data.typeName)) {
        found = true;
        break;
      }
    }
    // Collect available data names for helpful error output
    std::vector<std::string> availableData;
    for (const DataConfiguration::ConfiguredData &data : _dataConfig->data()) {
      availableData.push_back(data.name);
    }

    PRECICE_CHECK(found,
                  "Data \"{}\" used by mesh \"{}\" is not defined. "
                  "Currently defined data tags are: {}. "
                  "Please add <data:scalar name=\"{}\"/> or <data:vector name=\"{}\"/> to your configuration.",
                  dataNewMesh->getName(),
                  mesh->getName(),
                  fmt::join(availableData, ", "),
                  dataNewMesh->getName(),
                  dataNewMesh->getName());
  }
  _meshes.push_back(mesh);
}

const std::vector<PtrMesh> &MeshConfiguration::meshes() const
{
  return _meshes;
}

std::vector<PtrMesh> &MeshConfiguration::meshes()
{
  return _meshes;
}

bool MeshConfiguration::hasMeshName(const std::string &meshName) const
{
  auto iter = std::find_if(_meshes.begin(), _meshes.end(), [&meshName](const auto &mptr) {
    return mptr->getName() == meshName;
  });
  return iter != _meshes.end(); // if name was not found in _meshes, iter == _meshes.end()
}

mesh::PtrMesh MeshConfiguration::getMesh(
    const std::string &meshName) const
{
  for (const mesh::PtrMesh &mesh : _meshes) {
    if (mesh->getName() == meshName) {
      return mesh;
    }
  }
  return mesh::PtrMesh();
}

void MeshConfiguration::addNeededMesh(
    const std::string &participant,
    const std::string &mesh)
{
  PRECICE_TRACE(participant, mesh);
  if (_neededMeshes.count(participant) == 0) {
    std::vector<std::string> meshes;
    meshes.push_back(mesh);
    _neededMeshes.insert(std::pair<std::string, std::vector<std::string>>(participant, meshes));
  } else if (not utils::contained(mesh, _neededMeshes.find(participant)->second)) {
    _neededMeshes.find(participant)->second.push_back(mesh);
  }
}

void MeshConfiguration::insertMeshToMeshDimensionsMap(
    const std::string &mesh,
    int                dimensions)
{
  PRECICE_ASSERT(_meshDimensionsMap.count(mesh) == 0, "Mesh {} already exists in the mesh-dimensions map.", mesh);
  _meshDimensionsMap.insert(std::pair<std::string, int>(mesh, dimensions));
}

int MeshConfiguration::getDataDimensions(const std::string &meshName, const Data::typeName dataTypeName) const
{
  if (dataTypeName == Data::typeName::VECTOR) {
    PRECICE_ASSERT(_meshDimensionsMap.count(meshName) > 0, "Mesh {} does not exist in the mesh-dimensions map.", meshName);
    return _meshDimensionsMap.at(meshName);
  } else if (dataTypeName == Data::typeName::SCALAR) {
    return 1;
  }
  // We should never reach this point
  PRECICE_UNREACHABLE("Unknown data type defined on mesh \"{}\".", meshName);
};

} // namespace precice::mesh
