#include "CubitToNetgen.hpp"
#include "ElementConnectivity.hpp"
#include "MeshData.hpp"
#include "CubitInterface.hpp"
#include "CubitMessage.hpp"
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <sstream>

#include "NetgenCurver.hpp"
#include "NamedPeriodicIdentification.hpp"
#include "LiveVolMesh.hpp"
#include "netgen_meshing.hpp"

#include "RefFace.hpp"
#include "RefEdge.hpp"
#include "RefVertex.hpp"
#include "CubitVector.hpp"
#include "MeshExportInterface.hpp"
#include "CubitRefAccessor.hpp"
#include "RefVolume.hpp"
#include "GeometryQueryTool.hpp"


#include <map>
#include <memory>
#include <stdexcept>
#include <set>

static double triangle_area(const netgen::Point<3> &p0,
                            const netgen::Point<3> &p1,
                            const netgen::Point<3> &p2)
{
  double ux = p1(0) - p0(0), uy = p1(1) - p0(1), uz = p1(2) - p0(2);
  double vx = p2(0) - p0(0), vy = p2(1) - p0(1), vz = p2(2) - p0(2);
  double cx = uy * vz - uz * vy;
  double cy = uz * vx - ux * vz;
  double cz = ux * vy - uy * vx;
  return 0.5 * std::sqrt(cx * cx + cy * cy + cz * cz);
}

static double bilinear_quad_area(const netgen::Point<3> &p0,
                                 const netgen::Point<3> &p1,
                                 const netgen::Point<3> &p2,
                                 const netgen::Point<3> &p3)
{
  // Integrate the bilinear surface Jacobian with an 8x8 Gauss rule.  The
  // Jacobian norm is not polynomial for a warped quad, so the usual 2x2 rule
  // leaves a small but visible discrepancy against NGSolve's area integral.
  const double q[8] = {
      0.0198550717512319,
      0.1016667612931866,
      0.2372337950418355,
      0.4082826787521751,
      0.5917173212478249,
      0.7627662049581645,
      0.8983332387068134,
      0.9801449282487681,
  };
  const double w[8] = {
      0.0506142681451881,
      0.1111905172266872,
      0.1568533229389437,
      0.1813418916891810,
      0.1813418916891810,
      0.1568533229389437,
      0.1111905172266872,
      0.0506142681451881,
  };
  double area = 0.0;
  for (int iu = 0; iu < 8; iu++) {
    for (int iv = 0; iv < 8; iv++) {
      double u = q[iu];
      double v = q[iv];
      double du[3], dv[3];
      for (int k = 0; k < 3; k++) {
        du[k] = -(1.0 - v) * p0(k) + (1.0 - v) * p1(k)
              + v * p2(k) - v * p3(k);
        dv[k] = -(1.0 - u) * p0(k) - u * p1(k)
              + u * p2(k) + (1.0 - u) * p3(k);
      }
      double cx = du[1] * dv[2] - du[2] * dv[1];
      double cy = du[2] * dv[0] - du[0] * dv[2];
      double cz = du[0] * dv[1] - du[1] * dv[0];
      area += w[iu] * w[iv] * std::sqrt(cx * cx + cy * cy + cz * cz);
    }
  }
  return area;
}

static double surface_descriptor_mesh_area(netgen::Mesh &mesh, int descriptor)
{
  double area = 0.0;
  for (int sei = 1; sei <= mesh.GetNSE(); sei++) {
    const auto element = mesh.SurfaceElement(netgen::SurfaceElementIndex::FromNr1(sei));
    if (element.GetIndex().Nr1() != descriptor)
      continue;
    int np = element.GetNP();
    if (np != 3 && np != 4)
      continue;
    const auto p0 = mesh.Point(netgen::PointIndex(element[0]));
    const auto p1 = mesh.Point(netgen::PointIndex(element[1]));
    const auto p2 = mesh.Point(netgen::PointIndex(element[2]));
    if (np == 3) {
      area += triangle_area(p0, p1, p2);
    } else {
      const auto p3 = mesh.Point(netgen::PointIndex(element[3]));
      area += bilinear_quad_area(p0, p1, p2, p3);
    }
  }
  return area;
}


static std::string explicit_surface_label(int surface_id)
{
  std::string label = CubitInterface::get_entity_name("surface", surface_id);
  // Cubit reports its generated display name even when the user did not name
  // the entity.  That is not an authored boundary contract.
  if (label == "Surface " + std::to_string(surface_id) ||
      label == "Surface_" + std::to_string(surface_id) ||
      label == "surface_" + std::to_string(surface_id))
    return {};
  return label;
}

static std::string cubit_model_fingerprint()
{
  std::uint64_t hash = 1469598103934665603ull;            // FNV-1a
  auto mix = [&hash](const void *data, std::size_t size) {
    const auto *bytes = static_cast<const unsigned char *>(data);
    for (std::size_t i = 0; i < size; ++i) {
      hash ^= bytes[i];
      hash *= 1099511628211ull;
    }
  };
  auto mix_double = [&mix](double value) { mix(&value, sizeof value); };
  auto mix_int = [&mix](int value) { mix(&value, sizeof value); };
  auto mix_text = [&mix, &mix_int](const std::string &value) {
    mix_int((int)value.size());
    mix(value.data(), value.size());
  };
  auto mix_ids = [&mix_int](const std::vector<int> &ids) {
    mix_int((int)ids.size());
    for (int id : ids) mix_int(id);
  };
  std::ostringstream text;
  for (const char *kind : {"volume", "surface", "curve", "vertex"}) {
    const auto ids = CubitInterface::get_entities(kind);
    long long sum = 0;
    for (int id : ids) {
      sum += id;
      mix_int(id);
      const std::string type(kind);
      if (type == "vertex") {
        for (double c : CubitInterface::get_center_point("vertex", id)) mix_double(c);
      } else if (type == "curve") {
        mix_double(CubitInterface::get_curve_length(id));
        RefEdge *edge = cubit_to_netgen::cubit_get_ref_edge(id);
        if (!edge || !edge->start_vertex() || !edge->end_vertex())
          throw std::runtime_error("Cubit curve " + std::to_string(id) + " has no end vertices");
        mix_int(edge->start_vertex()->id());
        mix_int(edge->end_vertex()->id());
        CubitVector tangent;
        edge->tangent(edge->start_vertex()->coordinates(), tangent);
        mix_double(tangent.x());
        mix_double(tangent.y());
        mix_double(tangent.z());
      } else if (type == "surface") {
        mix_double(CubitInterface::get_surface_area(id));
        for (double c : CubitInterface::get_surface_normal(id)) mix_double(c);
        mix_text(explicit_surface_label(id));
      } else {
        mix_double(CubitInterface::get_volume_volume(id));
        for (double c : CubitInterface::get_center_point("volume", id)) mix_double(c);
        mix_text(CubitInterface::get_entity_name("volume", id));
      }
    }
    text << kind << ' ' << ids.size() << ':' << sum << ' ';
  }
  for (int id : CubitInterface::parse_cubit_list("node", "all")) {
    mix_int(id);
    for (double c : CubitInterface::get_nodal_coordinates(id)) mix_double(c);
  }
  for (int id : CubitInterface::parse_cubit_list("block", "all")) {
    mix_int(id);
    mix_text(CubitInterface::get_block_name(id));
    mix_ids(CubitInterface::get_block_volumes(id));
    for (const char *element : {"tet", "hex", "wedge", "pyramid"}) {
      const auto elements = CubitInterface::parse_cubit_list(element, "in block " + std::to_string(id));
      mix_text(element);
      // Node ordering is part of the mesh consumed by the converter.
      cubit_to_netgen::fingerprint_element_connectivity(elements,
        [element](int element_id) { return CubitInterface::get_connectivity(element, element_id); },
        mix_ids);
    }
  }
  // Sideset and nodeset names, through the interface the export uses.
  std::map<int, std::string> sideset_names, nodeset_names;
  {
    CubitBaseInterface *raw = CubitInterface::get_interface("MeshExport");
    const auto release = [](CubitBaseInterface *iface) { CubitInterface::release_interface(iface); };
    std::unique_ptr<CubitBaseInterface, decltype(release)> owner(raw, release);
    auto *iface = dynamic_cast<MeshExportInterface *>(raw);
    if (!iface) throw std::runtime_error("unable to get the Cubit MeshExport interface");
    iface->set_use_sequential_ids(false);
    iface->initialize_export();
    std::vector<SidesetHandle> sidesets;
    iface->get_sideset_list(sidesets);
    for (auto &handle : sidesets)
      sideset_names[iface->id_from_handle(handle)] = iface->get_sideset_name(handle);
    std::vector<NodesetHandle> nodesets;
    iface->get_nodeset_list(nodesets);
    for (auto &handle : nodesets)
      nodeset_names[iface->id_from_handle(handle)] = iface->get_nodeset_name(handle);
  }
  auto set_name = [](const std::map<int, std::string> &names, const char *kind, int id) {
    auto found = names.find(id);
    if (found == names.end())
      throw std::runtime_error(std::string("Cubit ") + kind + " " + std::to_string(id) +
                               " is missing from the MeshExport interface");
    return found->second;
  };
  for (int id : CubitInterface::parse_cubit_list("sideset", "all")) {
    mix_int(id);
    mix_text(set_name(sideset_names, "sideset", id));
    mix_ids(CubitInterface::get_sideset_surfaces(id));
    mix_ids(CubitInterface::get_sideset_curves(id));
    mix_ids(CubitInterface::get_sideset_tris(id));
    mix_ids(CubitInterface::get_sideset_quads(id));
  }
  for (int id : CubitInterface::parse_cubit_list("nodeset", "all")) {
    mix_int(id);
    mix_text(set_name(nodeset_names, "nodeset", id));
    mix_ids(CubitInterface::parse_cubit_list("node", "in nodeset " + std::to_string(id)));
  }
  text << "state " << std::hex << hash << std::dec << ' ';
  text << "nodes " << CubitInterface::get_node_count()
       << " tets " << CubitInterface::get_tet_count()
       << " hexes " << CubitInterface::get_hex_count()
       << " wedges " << CubitInterface::get_wedge_count()
       << " pyramids " << CubitInterface::get_pyramid_count()
       << " tris " << CubitInterface::get_tri_count()
       << " quads " << CubitInterface::get_quad_count();
  return text.str();
}

namespace cubit_to_netgen {
std::shared_ptr<netgen::Mesh> build(const Request & request, BuildMetadata *metadata)
{
  const int order = request.order;
  if (order < 1 || order > 5)
    throw std::invalid_argument("Curve order must be 1-5");
  // Extract linear mesh from Cubit (MeshData)
  MeshData md;
  md.require_volume_elements = true;
  const int build_order = std::max(2, order);
  if (!md.extract(build_order)) {
    PRINT_ERROR("Mesh extraction failed.\n");
    return {};
  }
  // Get the NetgenCurver that was used during extraction
  auto nc = md.get_netgen_curver();
  if (!nc) {
    PRINT_ERROR("NetgenCurver not available. Is Netgen installed?\n");
    return {};
  }

  auto ng_mesh = nc->get_ng_mesh();
  if (!ng_mesh) {
    PRINT_ERROR("Netgen mesh is null.\n");
    return {};
  }

  // ---- Set material labels (block name -> domain index) ----
  // Build domain_index map: block_id -> 1-based domain index
  std::map<int, int> block_to_domain;
  int dom_idx = 1;
  for (int bid : md.block_ids) {
    block_to_domain[bid] = dom_idx++;
  }

  const int ndomains = static_cast<int>(block_to_domain.size());

  // Set material names from Cubit block names
  for (int bid : md.block_ids) {
    std::string bname = CubitInterface::get_block_name(bid);
    if (bname.empty())
      bname = "volume_" + std::to_string(bid);
    ng_mesh->SetMaterial(block_to_domain[bid], bname);
  }

  // Update volume element domain indices (was hardcoded to 1)
  for (int ve_idx = 1; ve_idx <= ng_mesh->GetNE(); ve_idx++) {
    int elem_i = ve_idx - 1;  // 0-based into md.elements
    if (elem_i < (int)md.elements.size()) {
      auto it = block_to_domain.find(md.elements[elem_i].group_id);
      int di = (it != block_to_domain.end()) ? it->second : 1;
      ng_mesh->VolumeElement(netgen::ElementIndex::FromNr1(ve_idx))
          .SetIndex(netgen::VolumeRegionIndex::FromNr1(di));
    }
  }

  // Record user-authored sideset labels before same-material seam cleanup.
  // A same-domain internal surface is not a valid Netgen boundary, but an
  // explicitly labelled one must not disappear silently: it may represent a
  // user-intended interface or cut that needs distinct domain topology.
  std::map<int, std::string> surf_to_ssname;
  for (auto &sg : md.sidesets) {
    std::string ssname = sg.name.empty()
        ? "sideset_" + std::to_string(sg.id) : sg.name;
    surf_to_ssname[-sg.id] = ssname;
    for (int sid : CubitInterface::get_sideset_surfaces(sg.id))
      surf_to_ssname[sid] = ssname;
  }

  // ---- Fix FaceDescriptor DomainIn/DomainOut ----
  // NetgenCurver hardcodes DomainIn=1, DomainOut=0 for all faces.
  // Fix: use Cubit surface-volume topology to set correct domain indices.
  // This is required for periodic identification to work correctly.
  std::set<int> same_material_face_descriptors;
  std::map<int, std::string> labelled_same_material_surfaces;
  std::set<int> mesh_support_surface_ids;
  {
    // Build volume_id -> domain_index map
    std::map<int, int> vol_to_domain;
    for (int bid : md.block_ids) {
      std::vector<int> bvols = CubitInterface::get_block_volumes(bid);
      int di = block_to_domain[bid];
      for (int vid : bvols)
        vol_to_domain[vid] = di;
    }

    int nfd_fix = ng_mesh->GetNFD();
    for (int fi = 1; fi <= nfd_fix; fi++) {
      // BCProperty still holds original Cubit surface ID at this point
      int cubit_sid = ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).BCProperty();
      if (cubit_sid > 0)
        mesh_support_surface_ids.insert(cubit_sid);
      if (cubit_sid < 0) {
        // NetgenCurver recovered this direct/free face's owner from adjacent
        // volume elements.  Validate that handoff instead of overwriting every
        // synthetic descriptor with domain 1.
        int domin = ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).DomainIn();
        int domout = ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).DomainOut();
        bool valid_domin = domin >= 1 && domin <= ndomains;
        bool valid_domout = domout == 0 || (domout >= 1 && domout <= ndomains);
        if (!valid_domin || !valid_domout || domin == domout) {
          PRINT_ERROR("Free sideset descriptor %d has invalid domain ownership "
                      "(%d -> %d) for a %d-domain mesh.\n",
                      -cubit_sid, domin, domout, ndomains);
          return {};
        }
        continue;
      }
      if (cubit_sid == 0) continue;

      // Get parent volumes of this surface
      std::vector<int> parent_vols =
          CubitInterface::get_relatives("surface", cubit_sid, "volume");

      int domin = 0, domout = 0;
      if (parent_vols.size() >= 1) {
        auto it = vol_to_domain.find(parent_vols[0]);
        domin = (it != vol_to_domain.end()) ? it->second : 0;
      }
      if (parent_vols.size() >= 2) {
        auto it = vol_to_domain.find(parent_vols[1]);
        domout = (it != vol_to_domain.end()) ? it->second : 0;
      }
      ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).SetDomainIn(domin);
      ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).SetDomainOut(domout);
      if (domin > 0 && domin == domout) {
        std::string explicit_label;
        auto sideset = surf_to_ssname.find(cubit_sid);
        if (sideset != surf_to_ssname.end())
          explicit_label = sideset->second;
        else
          explicit_label = explicit_surface_label(cubit_sid);
        if (explicit_label.empty())
          same_material_face_descriptors.insert(fi);
        else
          labelled_same_material_surfaces[cubit_sid] = explicit_label;
      }
    }
  }

  if (!labelled_same_material_surfaces.empty()) {
    for (const auto &[surface_id, label] : labelled_same_material_surfaces) {
      PRINT_ERROR("Same-material internal surface %d is explicitly labelled "
                  "'%s'. Netgen cannot encode it as a boundary with identical "
                  "DomainIn/DomainOut. Remove that surface from the sideset, "
                  "or model the intended interface/cut with distinct domains.\n",
                  surface_id, label.c_str());
    }
    return {};
  }

  // A Cubit webcut may split one material volume only to provide CAD curves
  // for a conforming mesh copy. Those conforming faces are not FE boundaries: both adjacent volume
  // elements carry the same material/domain index. Keeping their triangles in
  // the .vol creates invalid DomainIn == DomainOut surface rows and makes
  // NGSolve treat a meshing seam as physics. Remove only the surface elements;
  // shared volume nodes/edges remain untouched and conforming.
  if (!same_material_face_descriptors.empty()) {
    int removed_same_material_surfaces = 0;
    for (int sei = ng_mesh->GetNSE() - 1; sei >= 0; --sei) {
      const auto sei_index = netgen::SurfaceElementIndex::FromNr0(sei);
      auto surface_element = ng_mesh->SurfaceElements()[sei_index];
      if (same_material_face_descriptors.count(surface_element.GetIndex().Nr1())) {
        ng_mesh->SurfaceElements().DeleteElement(sei_index);
        removed_same_material_surfaces++;
      }
    }

    const int old_nfd = ng_mesh->GetNFD();
    std::vector<int> old_to_new(old_nfd + 1, 0);
    std::vector<netgen::FaceDescriptor> retained_descriptors;
    retained_descriptors.reserve(
        old_nfd - static_cast<int>(same_material_face_descriptors.size()));
    for (int fi = 1; fi <= old_nfd; ++fi) {
      if (same_material_face_descriptors.count(fi))
        continue;
      const auto &old_fd = ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi));
      netgen::FaceDescriptor new_fd(
          old_fd.SurfNr(), old_fd.DomainIn(), old_fd.DomainOut(),
          old_fd.TLOSurface());
      new_fd.SetBCProperty(old_fd.BCProperty());
      new_fd.SetSurfColour(old_fd.SurfColour());
      new_fd.SetDomainInSingular(old_fd.DomainInSingular());
      new_fd.SetDomainOutSingular(old_fd.DomainOutSingular());
      retained_descriptors.push_back(new_fd);
      old_to_new[fi] = static_cast<int>(retained_descriptors.size());
    }
    for (auto &&surface_element : ng_mesh->SurfaceElements()) {
      const int old_index = surface_element.GetIndex().Nr1();
      if (old_index <= 0 || old_index > old_nfd || old_to_new[old_index] == 0) {
        PRINT_ERROR("Cannot remap retained surface element descriptor %d.\n",
                    old_index);
        return {};
      }
      surface_element.SetIndex(
          netgen::FaceRegionIndex::FromNr1(old_to_new[old_index]));
    }
    ng_mesh->ClearFaceDescriptors();
    for (const auto &descriptor : retained_descriptors)
      ng_mesh->AddFaceDescriptor(descriptor);

    PRINT_INFO("Removed %d same-material internal seam surface elements and "
               "%d unused face descriptors.\n",
               removed_same_material_surfaces,
               static_cast<int>(same_material_face_descriptors.size()));
    same_material_face_descriptors.clear();
  }

  // ---- Set boundary labels (sideset name -> bc number) ----
  // FaceDescriptors have BCProperty set to Cubit surface ID, which can be
  // larger than the number of FaceDescriptors.  NGSolve expects BCProperty
  // to be a contiguous 1-based index into the bcnames array.  Remap here.
  int nfd = ng_mesh->GetNFD();

  // Read Cubit surface IDs before remapping.
  std::vector<int> orig_surf_ids(nfd);
  for (int fi = 1; fi <= nfd; fi++)
    orig_surf_ids[fi - 1] = ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).BCProperty();

  // Set BCName and remap BCProperty to contiguous 1-based index
  ng_mesh->SetNBCNames(nfd);
  for (int fi = 1; fi <= nfd; fi++) {
    int bc_prop = orig_surf_ids[fi - 1];

    // Determine label
    std::string label;
    auto it = surf_to_ssname.find(bc_prop);
    if (it != surf_to_ssname.end()) {
      label = it->second;
    } else {
      label = CubitInterface::get_entity_name("surface", bc_prop);
      if (label.empty())
        label = "surface_" + std::to_string(bc_prop);
    }
    for (auto &ch : label) if (ch == ' ') ch = '_';

    // Remap BCProperty: Cubit surface ID -> contiguous index fi
    ng_mesh->GetFaceDescriptor(netgen::FaceRegionIndex::FromNr1(fi)).SetBCProperty(fi);
    ng_mesh->SetBCName(fi - 1, label);
  }

  // For order=1: reset curving
  if (order == 1) {
    ng_mesh->BuildCurvedElements(1);
  }

  // ---- Cubit curve sidesets -> Netgen CD2 (BBND edge) names ----
  // CD2 names use the 1-based EdgeDescriptor index, not the Cubit curve ID
  // or the adjacent face descriptor. Each represented curve owns one label.
  {
    const auto &curve_edges = nc->get_cubit_curve_to_ng_edge();
    std::map<int, std::string> edge_labels;
    for (const auto &sg : md.sidesets) {
      auto curves = CubitInterface::get_sideset_curves(sg.id);
      if (curves.empty()) continue;
      std::string label = sg.name.empty() ? "sideset_" + std::to_string(sg.id) : sg.name;
      for (auto &ch : label) if (ch == ' ') ch = '_';
      if (label == "default") {
        PRINT_ERROR("Curve sideset %d uses reserved BBND name 'default'.\n", sg.id);
        return {};
      }
      for (int cid : curves) {
        auto edge = curve_edges.find(cid);
        if (edge == curve_edges.end()) {
          PRINT_ERROR("Curve sideset %d '%s': curve %d cannot be represented "
                      "as a complete BBND edge in the exported volume mesh.\n",
                      sg.id, label.c_str(), cid);
          return {};
        }
        auto previous = edge_labels.find(edge->second);
        if (previous != edge_labels.end() && previous->second != label) {
          PRINT_ERROR("Curve %d has conflicting BBND sideset names '%s' and '%s'.\n",
                      cid, previous->second.c_str(), label.c_str());
          return {};
        }
        edge_labels[edge->second] = label;
      }
    }
    for (const auto &entry : edge_labels)
      ng_mesh->EnsureEdgeDescriptor(entry.first).SetName(entry.second);
  }

  // ---- Cubit nodesets -> Netgen CD3 (BBBND vertex) names ----
  // Preserve Cubit nodeset names on their mesh vertices.
  {
    const auto &nid_to_pi = nc->get_cubit_nid_to_ng_pi();
    int cd3_names_written = 0;
    int point_elements_written = 0;
    for (const auto &ns : md.nodesets) {
      if (ns.name.empty()) continue;

      // Collect the mesh-node ids actually in this nodeset.  The
      // MeshExportInterface path (ns.node_ids) works for node-based
      // nodesets but returns empty for nodesets defined by geometric
      // entities (vertex/curve/surface/volume).  Fall back to
      // CubitInterface::get_nodeset_children and expand any vertex
      // entries via parse_cubit_list("node", "in vertex N").
      std::vector<int> mesh_nodes(ns.node_ids.begin(), ns.node_ids.end());
      if (mesh_nodes.empty()) {
        std::vector<int> nl, vl, sl, cl, xl;
        CubitInterface::get_nodeset_children(ns.id, nl, vl, sl, cl, xl);
        mesh_nodes.insert(mesh_nodes.end(), nl.begin(), nl.end());
        // Expand vertices to mesh nodes
        for (int vid : xl) {
          std::string spec = "in vertex " + std::to_string(vid);
          auto nids = CubitInterface::parse_cubit_list("node", spec);
          mesh_nodes.insert(mesh_nodes.end(), nids.begin(), nids.end());
        }
        for (int eid : cl) {
          auto nids = CubitInterface::parse_cubit_list(
              "node", "in curve " + std::to_string(eid));
          mesh_nodes.insert(mesh_nodes.end(), nids.begin(), nids.end());
        }
        for (int eid : sl) {
          auto nids = CubitInterface::parse_cubit_list(
              "node", "in surface " + std::to_string(eid));
          mesh_nodes.insert(mesh_nodes.end(), nids.begin(), nids.end());
        }
        for (int eid : vl) {
          auto nids = CubitInterface::parse_cubit_list(
              "node", "in volume " + std::to_string(eid));
          mesh_nodes.insert(mesh_nodes.end(), nids.begin(), nids.end());
        }

      }

      if (mesh_nodes.empty()) {
        PRINT_WARNING("Nodeset export: nodeset '%s' (id=%d) has no mesh nodes; "
                      "CD3 name will be unused.\n", ns.name.c_str(), ns.id);
        continue;
      }

      // AddCD3Name returns the 0-based slot it assigned.  Element0d's
      // `index` field is what Netgen's .vol writer emits as the "1 GND"
      // line in the cd3names section (1-based), so bump to match.
      int cd3_slot = ng_mesh->AddCD3Name(ns.name);
      int cd3_idx = cd3_slot + 1;  // 1-based index for Element0d
      cd3_names_written++;
      PRINT_INFO("Nodeset export: AddCD3Name('%s') -> slot %d, element index %d\n",
                 ns.name.c_str(), cd3_slot, cd3_idx);
      for (int nid : mesh_nodes) {
        auto it = nid_to_pi.find(nid);
        if (it == nid_to_pi.end()) continue;
        const auto pi = netgen::PointIndex::FromNr1(it->second);
        ng_mesh->pointelements.Append(netgen::Element0d(
            pi, netgen::VertexRegionIndex::FromNr1(cd3_idx)));
        point_elements_written++;
      }
    }
    if (cd3_names_written > 0) {
      PRINT_INFO("Nodeset export: %d CD3 name(s), %d Element0d point(s)\n",
                 cd3_names_written, point_elements_written);
    }
  }

  // Explicit metadata only, after curving and final descriptor/BC labeling.

  NamedPeriodicResult periodic_result;
  if (request.has_periodic && request.kelvin_translation)
    throw std::invalid_argument("One periodic group per mesh");
  if (metadata && !request.kelvin_translation)
    for (int index = 0; index < nfd; ++index)
      if (ng_mesh->GetBCName(index) == "kelvin_int" || ng_mesh->GetBCName(index) == "kelvin_ext")
        throw std::invalid_argument("Kelvin boundaries require the Kelvin offset and matching distance");
  NamedPeriodicContract periodic = request.periodic;
  if (request.kelvin_translation)
    periodic = kelvin_periodic_contract(*ng_mesh, *request.kelvin_translation, request.kelvin_match);
  if (request.has_periodic || request.kelvin_translation)
    periodic_result = apply_named_periodic_identification(*ng_mesh, periodic);

  auto geometry = std::dynamic_pointer_cast<LiveCubitGeometry>(ng_mesh->GetGeometry());
  if (!geometry)
    throw std::runtime_error("The mesh carries no live Cubit geometry");
  geometry->owner = nc;
  geometry->periodic_triangles = std::move(periodic_result.triangles);
  geometry->model_fingerprint = cubit_model_fingerprint;
  geometry->built_fingerprint = cubit_model_fingerprint();
  if (metadata)
    {
      metadata->curving = nc->edge_diagnostics_json();
      metadata->original_surfaces = orig_surf_ids;
      metadata->periodic_name = periodic.name;
      metadata->periodic = std::move(periodic_result);
      for (int block : CubitInterface::parse_cubit_list("block", "all"))
        {
          if (std::find(md.block_ids.begin(), md.block_ids.end(), block) == md.block_ids.end())
            continue;
          auto label = CubitInterface::get_block_name(block);
          if (label.empty()) label = "volume_" + std::to_string(block);
          auto volumes = CubitInterface::parse_cubit_list("volume", "in block " + std::to_string(block));
          if (volumes.empty())
            metadata->mesh_only_materials.push_back(label);
          else
            for (int volume : volumes)
              metadata->materials[label] += CubitInterface::get_volume_volume(volume);
        }
      for (int index = 1; index <= nfd; ++index)
        {
          const int surface = orig_surf_ids[index - 1];
          const double area = surface < 0 ? surface_descriptor_mesh_area(*ng_mesh, index)
                                         : CubitInterface::get_surface_area(surface);
          metadata->boundaries[ng_mesh->GetBCName(index - 1)] += area;
        }
      for (int curve : CubitInterface::parse_cubit_list("curve", "all"))
        {
          const auto parents = CubitInterface::parse_cubit_list("surface", "in curve " + std::to_string(curve));
          if (parents.size() >= 2 && mesh_support_surface_ids.count(parents[0]) &&
              mesh_support_surface_ids.count(parents[1]) &&
              !CubitInterface::parse_cubit_list("edge", "in curve " + std::to_string(curve)).empty())
            metadata->edges["curve_" + std::to_string(curve)] = CubitInterface::get_curve_length(curve);
        }
    }
  nc->release_mesh();
  return ng_mesh;
}
} // namespace cubit_to_netgen
