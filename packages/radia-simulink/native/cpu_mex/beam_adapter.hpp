#pragma once

#include "mex.h"

#include <memory>

namespace rad_hdiv { class HDivFieldEvaluator; }

namespace radia::matlab::beam {

void BeamStep(int, mxArray**, int, const mxArray**);
void BeamTrack(int, mxArray**, int, const mxArray**);
void Propagate(int, mxArray**, int, const mxArray**);
void CanonicalHamiltonianJet(int, mxArray**, int, const mxArray**);
void LieMapTensorsSpoly(int, mxArray**, int, const mxArray**);
void LieDragtFinnFactorize(int, mxArray**, int, const mxArray**);
void LieApplyDragtFinnBatch(int, mxArray**, int, const mxArray**);
void TrackReferenceOrbit3DCommand(int object_key, int, mxArray**, int, const mxArray**);
void BeamTrackReferenceOrbitToPlane(
    const std::shared_ptr<rad_hdiv::HDivFieldEvaluator>& field, int object_key,
    int, mxArray**, int, const mxArray**);

}
