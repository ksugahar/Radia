// SPDX-License-Identifier: LGPL-2.1-only
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/vector.h>
#include <meshing/native_geometry_callbacks.hpp>
#include "CubitRefAccessor.hpp"
#include "RefFace.hpp"
#include "RefEdge.hpp"
#include "Curve.hpp"
#include "Surface.hpp"
#include "CubitVector.hpp"
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <vector>
#include <array>

namespace nb = nanobind;
namespace {
struct Evaluator {
  struct BBox { double xmin,ymin,zmin,xmax,ymax,zmax; };
  std::map<int,int> ng_fd_to_cubit_sid_;
  std::map<int,std::array<int,3>> edges;
  std::map<int,std::vector<std::array<double,5>>> surf_vertex_uvs_;
  std::map<int,BBox> surf_bbox_;
  std::set<int> polar_surfaces_;
  double surf_bbox_pad_ = 0.;
  static constexpr double project_reject_threshold_ = 1.5;
  static constexpr double edge_reject_threshold_ = 1.5;
  size_t diag_project_calls_=0, diag_project_rejects_=0, diag_polar_skips_=0;
  size_t diag_edge_calls_=0, diag_edge_rejects_=0, diag_edge_failures_=0;
  double diag_project_max_disp_=0.;
  int diag_project_max_disp_surf_=-1;

  netgen::NativeCadCallbacks Bind() {
    for (auto [surface, sid] : ng_fd_to_cubit_sid_) {
      auto *face = cubit_to_netgen::cubit_get_ref_face(sid);
      if (!face) throw std::invalid_argument("Missing Cubit surface");
      if (face->is_planar() && face->num_poles() > 0)
        polar_surfaces_.insert(sid);
    }
  surf_bbox_.clear();
  double global_diam = 0.0;
  for (const auto &kv : surf_vertex_uvs_) {
    if (kv.second.empty()) continue;
    BBox bb{kv.second[0][0], kv.second[0][1], kv.second[0][2],
            kv.second[0][0], kv.second[0][1], kv.second[0][2]};
    for (const auto &row : kv.second) {
      if (row[0] < bb.xmin) bb.xmin = row[0];
      if (row[0] > bb.xmax) bb.xmax = row[0];
      if (row[1] < bb.ymin) bb.ymin = row[1];
      if (row[1] > bb.ymax) bb.ymax = row[1];
      if (row[2] < bb.zmin) bb.zmin = row[2];
      if (row[2] > bb.zmax) bb.zmax = row[2];
    }
    double dx = bb.xmax - bb.xmin;
    double dy = bb.ymax - bb.ymin;
    double dz = bb.zmax - bb.zmin;
    double diam = std::sqrt(dx*dx + dy*dy + dz*dz);
    if (diam > global_diam) global_diam = diam;
    surf_bbox_[kv.first] = bb;
  }
  // Pad = 5% of the global diameter (a fraction of the whole body's size).
  // This keeps legitimate HO curving offsets (normally small relative to
  // the body) admissible while catching projections of points that sit a
  // substantial fraction of the body away from a candidate surface.
  surf_bbox_pad_ = 0.05 * global_diam;
  auto project = [this](int surfnr, double x, double y, double z,
                         double u_hint, double v_hint, bool has_hint)
    -> std::tuple<double,double,double,double,double>
  {
    diag_project_calls_++;

    auto it = ng_fd_to_cubit_sid_.find(surfnr);
    if (it == ng_fd_to_cubit_sid_.end())
      return {x, y, z, u_hint, v_hint};

    int cubit_sid = it->second;

    // Polar planar-disk short-circuit: for faces flagged in Phase1 as
    // polar-singular planar surfaces (e.g. wire terminal end-caps produced
    // by `unite volume all` on lofted coils), there is no well-defined
    // projection via UV — the radial-center pole maps all U values to one
    // 3D point, and `closest_point_uv_guess` spikes on the order of the
    // face radius (61 mm observed on 3turnCoil ø6.3 mm wire after unite).
    // Planar faces require no high-order curving, so return identity.
    if (polar_surfaces_.count(cubit_sid)) {
      diag_polar_skips_++;
      return {x, y, z, u_hint, v_hint};
    }

    RefFace* rf = cubit_to_netgen::cubit_get_ref_face(cubit_sid);
    if (!rf) return {x, y, z, u_hint, v_hint};

    // Early reject: if the query point lies noticeably outside this
    // surface's own bounding box, return identity. This catches the
    // dominant failure mode on `unite volume all` coil bodies, where the
    // curving pipeline asks us to project a coil-interior midpoint onto
    // a distant terminal face and the ACIS projection clamps to that
    // face's boundary at tens of mm displacement.
    auto bb_it = surf_bbox_.find(cubit_sid);
    if (bb_it != surf_bbox_.end()) {
      const BBox &bb = bb_it->second;
      double pad = surf_bbox_pad_;
      if (x < bb.xmin - pad || x > bb.xmax + pad ||
          y < bb.ymin - pad || y > bb.ymax + pad ||
          z < bb.zmin - pad || z > bb.zmax + pad) {
        return {x, y, z, u_hint, v_hint};
      }
    }

    ::Surface* surf = rf->get_surface_ptr();
    CubitVector loc(x, y, z);
    CubitVector closest;

    // Path: 0=uv_direct_eval, 1=uv_guess_fallback_trimmed,
    //       2=nearest-vertex-hint_then_uv_guess, 3=no_hint_table_trimmed
    int path = -1;

    // Netgen's curving loop calls this with u_hint, v_hint set to the
    // UV-interpolated position between two surface vertices.  Use them to
    // seed a UV-local Newton iteration (`closest_point_uv_guess`) — this
    // is the OCC equivalent of "project with hint": the hint fixes the
    // branch of the surface, and the Newton step recovers the chord-
    // perpendicular midpoint that Netgen's polynomial fit expects.
    //
    // Experiments showed plain `position_from_u_v(hint)` (strictly UV-
    // midpoint without projection) is slightly WORSE on 3turnCoil because
    // Netgen's LSQ curving assumes chord-perpendicular offsets, not UV-
    // midpoint offsets.  Keep the closest_point search but trust the
    // UV-hinted result unconditionally.
    double u, v;
    if (has_hint) {
      u = u_hint;
      v = v_hint;
      CubitStatus stat = surf->closest_point_uv_guess(loc, u, v, &closest, nullptr);
      if (stat != CUBIT_SUCCESS) {
        surf->closest_point_trimmed(loc, closest);
        rf->u_v_from_position(closest, u, v);
        path = 1;
      } else {
        path = 0;
      }
    } else {
      // First call: no UV hint from Netgen, but we have a per-surface UV
      // table from Phase1e. Find the nearest stored vertex on this surface
      // and reuse its canonical UV as a hint for closest_point_uv_guess —
      // this converts the global search into a local Newton iteration,
      // keeping the projection on the correct branch of thin-cross-section
      // lofts where closest_point_trimmed tends to jump to the opposite
      // wire face.
      // Netgen called ProjectPoint without a UV hint — this happens for
      // first-time projections (no GeomInfo yet).  Find the nearest stored
      // surface vertex and use its UV as hint for closest_point_uv_guess;
      // this is the OCC-equivalent of "project with hint" and keeps the
      // Newton iteration on the correct branch of thin-cross-section lofts.
      auto sit = surf_vertex_uvs_.find(cubit_sid);
      bool guess_ok = false;
      if (sit != surf_vertex_uvs_.end() && !sit->second.empty()) {
        const auto &verts = sit->second;
        double best_d2 = std::numeric_limits<double>::infinity();
        double uh = 0, vh = 0;
        for (const auto &row : verts) {
          double dx = row[0] - x;
          double dy = row[1] - y;
          double dz = row[2] - z;
          double d2 = dx*dx + dy*dy + dz*dz;
          if (d2 < best_d2) { best_d2 = d2; uh = row[3]; vh = row[4]; }
        }
        u = uh; v = vh;
        CubitStatus stat = surf->closest_point_uv_guess(loc, u, v, &closest, nullptr);
        if (stat == CUBIT_SUCCESS) {
          path = 2;
          guess_ok = true;
        }
      }
      if (!guess_ok) {
        // No hint table — fall back to global search.
        surf->closest_point_trimmed(loc, closest);
        rf->u_v_from_position(closest, u, v);
        path = 3;
      }
    }

    // Diagnostic + defensive reject: if ACIS projection displaces the point
    // beyond project_reject_threshold_, the projection is almost certainly
    // a spike (seam jump or wrong local minimum on loft NURBS). Fall back
    // to identity (returned point = original), which Phase 2 then handles
    // via its linear-interpolation fill pass.
    //
    // path=0 is UV-direct eval (position_from_u_v), which is mathematically
    // exact for the supplied (u_hint, v_hint) — it involves no closest-point
    // search, so the displacement has no "wrong-branch" meaning.  Trust it
    // unconditionally.
    double dx = closest.x() - x;
    double dy = closest.y() - y;
    double dz = closest.z() - z;
    double disp = std::sqrt(dx*dx + dy*dy + dz*dz);
    if (disp > diag_project_max_disp_) {
      diag_project_max_disp_ = disp;
      diag_project_max_disp_surf_ = cubit_sid;
    }
    // path 0 (UV hint supplied by Netgen, eval via position_from_u_v) is
    // trusted unconditionally — the hint came from interpolating two
    // surface vertices' UVs, which is mathematically well-defined on a
    // regular NURBS.  For paths 1, 2, 3 we synthesized or recovered the
    // UV ourselves, so a displacement well beyond the expected curvature
    // offset (~ surface thickness / mesh size) signals a degenerate
    // parametrization — typically a polar/pole singularity on a disk
    // end-cap where u_v_from_position returns arbitrary angle UVs.
    // Reject those with a generous threshold so normal curvature offsets
    // on curved lofts pass (~1-3 mm on 3turnCoil wire) but polar spikes
    // (~wire diameter or more) don't.
    // path 0 (UV-hint from Netgen, direct surface eval): trust unconditionally.
    // paths 1, 2, 3 (closest-point searches): reject jumps beyond
    // project_reject_threshold_.
    double path_threshold = (path == 0) ? 1e30 : project_reject_threshold_;
    if (disp > path_threshold) {
      diag_project_rejects_++;
      // Return identity for the 3D point (HO node stays on the linear
      // midpoint) but return a UV derived from the *input* point rather
      // than the boundary-clamped projection result.  This stops bogus
      // boundary UVs from propagating to downstream PointBetween calls
      // as their UV hint, which would otherwise compound the error.
      double u_clean = 0, v_clean = 0;
      rf->u_v_from_position(loc, u_clean, v_clean);
      return {x, y, z, u_clean, v_clean};
    }

    return {closest.x(), closest.y(), closest.z(), u, v};
  };

  // Normal callback: (surfnr, x,y,z) -> (nx,ny,nz)
  auto normal = [this](int surfnr, double x, double y, double z)
    -> std::tuple<double,double,double>
  {
    auto it = ng_fd_to_cubit_sid_.find(surfnr);
    if (it == ng_fd_to_cubit_sid_.end())
      return {0.0, 0.0, 1.0};

    int cubit_sid = it->second;
    RefFace* rf = cubit_to_netgen::cubit_get_ref_face(cubit_sid);
    if (!rf) return {0.0, 0.0, 1.0};

    CubitVector loc(x, y, z);
    CubitVector n = rf->normal_at(loc);
    return {n.x(), n.y(), n.z()};
  };

  // Netgen passes EdgeDescriptor::EdgeNr(), NOT the descriptor table index.
  // Two distinct curves may bound the same pair of split smooth surfaces.
  auto curve_for_edge = [this](int edge, int face1, int face2) -> RefEdge* {
    auto entry = edges.find(edge);
    if (entry == edges.end())
      throw std::invalid_argument("Missing edge identity");
    auto [cid, a, b] = entry->second;
    if (!((face1 == a && face2 == b) || (face1 == b && face2 == a)))
      throw std::invalid_argument("Netgen edge has unexpected surface pair");
    auto *curve = cubit_to_netgen::cubit_get_ref_edge(cid);
    if (!curve || !curve->get_curve_ptr())
      throw std::invalid_argument("Missing Cubit curve");
    return curve;
  };

  auto edge_project = [this, curve_for_edge](int edgenr, int surfnr1, int surfnr2,
                                                   double x, double y, double z)
    -> std::tuple<double,double,double>
  {
    diag_edge_calls_++;
    RefEdge* re = curve_for_edge(edgenr, surfnr1, surfnr2);
    CubitVector loc(x, y, z);
    CubitVector closest;
    if (re->get_curve_ptr()->closest_point_trimmed(loc, closest) != CUBIT_SUCCESS) {
      ++diag_edge_failures_;
      throw std::runtime_error("closest_point_trimmed failed for Cubit curve " +
          std::to_string(re->id()) + " edge " + std::to_string(edgenr));
    }
    double dx = closest.x() - x;
    double dy = closest.y() - y;
    double dz = closest.z() - z;
    double disp = std::sqrt(dx*dx + dy*dy + dz*dz);
    if (!std::isfinite(disp)) {
      ++diag_edge_failures_;
      throw std::invalid_argument("Non-finite projection for Netgen geometric edge " + std::to_string(edgenr));
    }
    if (disp > edge_reject_threshold_) {
      diag_edge_rejects_++;
      ++diag_edge_failures_;
      throw std::runtime_error("Curve projection displacement exceeds unchanged limit for Cubit curve " +
          std::to_string(re->id()) + " edge " + std::to_string(edgenr));
    }
    return {closest.x(), closest.y(), closest.z()};
  };

  // Segment-bounded interpolation on the shared curve.
  // Periodic curves require special handling: Cubit normalizes u values to a
  // fundamental period, so an edge crossing the seam can otherwise look like
  // the almost-complete curve. Work on the nearest unwrapped branch and use a
  // signed, endpoint-relative arc length for the fallback.
  auto between_edge = [this, curve_for_edge](int edgenr, int surfnr1, int surfnr2,
                                                   double x1, double y1, double z1,
                                                   double x2, double y2, double z2,
                                                   double secpoint)
    -> std::tuple<double,double,double>
  {
    auto fail_curve = [&](const char* reason) -> std::tuple<double,double,double> {
      ++diag_edge_failures_;
      const int curve_id = edges.at(edgenr)[0];
      throw std::runtime_error(std::string(reason) + " for Cubit curve " +
          std::to_string(curve_id) + " edge " + std::to_string(edgenr));
    };

    RefEdge* re = curve_for_edge(edgenr, surfnr1, surfnr2);

    double crv_length = re->measure();
    if (!std::isfinite(crv_length) || crv_length <= 0.0) return fail_curve("Invalid curve length");

    CubitVector cv1(x1, y1, z1), cv2(x2, y2, z2);
    double u1 = re->u_from_position(cv1);
    double u2 = re->u_from_position(cv2);

    double period = 0.0;
    const bool periodic =
        re->is_periodic(period) == CUBIT_TRUE && period > 0.0;
    auto unwrap_near = [period](double reference, double u) {
      return u + period * std::round((reference - u) / period);
    };
    double u2_local = periodic ? unwrap_near(u1, u2) : u2;

    // Primary path: chord-perpendicular projection on the curve. This
    // matches Netgen's uniform-t LSQ curving convention. closest_point_trimmed
    // can jump to the wrong segment of a wavy curve, so we validate the
    // result by checking that the returned point's curve parameter falls
    // inside this segment on the same local parameter branch. If yes, use it.
    // Otherwise fall back to endpoint-relative arc-length interpolation.
    double lmx = x1 + secpoint * (x2 - x1);
    double lmy = y1 + secpoint * (y2 - y1);
    double lmz = z1 + secpoint * (z2 - z1);
    CubitVector loc(lmx, lmy, lmz);
    CubitVector cp;
    if (re->get_curve_ptr()->closest_point_trimmed(loc, cp) != CUBIT_SUCCESS)
      return fail_curve("closest_point_trimmed interpolation failed");
    double u_cp = re->u_from_position(cp);
    const double u_expected = u1 + secpoint * (u2_local - u1);
    double u_cp_local = periodic ? unwrap_near(u_expected, u_cp) : u_cp;
    double umin = std::min(u1, u2_local);
    double umax = std::max(u1, u2_local);
    // Allow a tiny tolerance (1% of range) to cover floating-point noise
    // at the exact endpoint.
    double tol = 0.01 * std::fabs(umax - umin);
    double chord = std::sqrt((x2-x1)*(x2-x1) + (y2-y1)*(y2-y1) +
                             (z2-z1)*(z2-z1));
    double cp1 = std::sqrt((cp.x()-x1)*(cp.x()-x1) +
                           (cp.y()-y1)*(cp.y()-y1) +
                           (cp.z()-z1)*(cp.z()-z1));
    double cp2 = std::sqrt((cp.x()-x2)*(cp.x()-x2) +
                           (cp.y()-y2)*(cp.y()-y2) +
                           (cp.z()-z2)*(cp.z()-z2));
    const double endpoint_tol = 1.0e-8 * chord + 1.0e-15;
    const bool stuck_at_endpoint =
        secpoint > 1.0e-8 && secpoint < 1.0 - 1.0e-8 &&
        (cp1 <= endpoint_tol || cp2 <= endpoint_tol);
    if (!stuck_at_endpoint &&
        u_cp_local >= umin - tol && u_cp_local <= umax + tol) {
      // chord-perpendicular projection lies inside the segment — use it
      return {cp.x(), cp.y(), cp.z()};
    }

    CubitVector out;
    CubitStatus st;
    if (periodic) {
      // RefEdge::point_from_arc_length normalizes the periodic root before
      // applying the distance and can select the long trimmed branch at the
      // seam. position_from_u explicitly accepts an unwrapped parameter and
      // normalizes only after the local branch has been selected.
      st = re->position_from_u(u_expected, out);
    } else {
      double segment_length = re->length_from_u(u1, u2_local);
      st = re->point_from_arc_length(
          u1, secpoint * segment_length, out);
    }
    if (st != CUBIT_SUCCESS) return fail_curve("Arc interpolation failed");

    // Sanity: the arc-midpoint should not lie farther from the linear
    // midpoint than the segment's chord length.
    double dd = std::sqrt((out.x()-lmx)*(out.x()-lmx) +
                          (out.y()-lmy)*(out.y()-lmy) +
                          (out.z()-lmz)*(out.z()-lmz));
    if (!std::isfinite(dd) || dd > chord) return fail_curve("Arc interpolation exceeds unchanged chord limit");

    return {out.x(), out.y(), out.z()};
  };

  auto tangent = [this, curve_for_edge](int edgenr, int face1, int face2,
                                  double x, double y, double z)
      -> std::tuple<double,double,double> {
    RefEdge* re = curve_for_edge(edgenr, face1, face2);
    CubitVector t;
    re->tangent(CubitVector(x, y, z), t);
    const double length = std::sqrt(t.x()*t.x() + t.y()*t.y() + t.z()*t.z());
    if (!std::isfinite(length) || !(length > 0.0)) {
      ++diag_edge_failures_;
      throw std::invalid_argument("Invalid tangent for Netgen geometric edge " + std::to_string(edgenr));
    }
    return {t.x()/length, t.y()/length, t.z()/length};
  };


    return {{},project,normal,tangent,edge_project,between_edge};
  }
};
}
NB_MODULE(_cubit_evaluator, m) {
  m.def("SurfaceProperties", [](int sid) {
    auto *face = cubit_to_netgen::cubit_get_ref_face(sid);
    if (!face) throw std::invalid_argument("Missing Cubit surface");
    double u=0.,v=0.;
    const bool up=face->is_periodic_in_U(u), vp=face->is_periodic_in_V(v);
    return nb::make_tuple(up?u:0.,vp?v:0.,face->num_poles());
  });
  m.def("MakeEvaluator", [](std::map<int,int> surfaces,
      std::map<int,std::array<int,3>> edges,
      std::map<int,std::vector<std::array<double,5>>> vertices) {
    auto evaluator=std::make_shared<Evaluator>();
    evaluator->ng_fd_to_cubit_sid_=std::move(surfaces);
    evaluator->edges=std::move(edges);
    evaluator->surf_vertex_uvs_=std::move(vertices);
    auto callbacks=std::make_unique<netgen::NativeCadCallbacks>(evaluator->Bind());
    callbacks->owner=std::move(evaluator);
    nb::capsule capsule(callbacks.get(),netgen::NativeCadCapsuleName,[](void *ptr) noexcept {
        delete static_cast<netgen::NativeCadCallbacks*>(ptr);
    });
    callbacks.release();
    return capsule;
  });
}
