void BeamOrbit3D(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "radia_mex('beam.orbit.track_reference_3d', config)");
    if (!mxIsStruct(in[1]) || mxGetNumberOfElements(in[1]) != 1)
        BadArgument("orbit config must be a scalar struct");
    const auto* token = mxGetField(in[1], 0, "radia_object");
    if (!token)
        BadArgument("orbit config requires a checked Radia object handle");
    const std::lock_guard<std::mutex> guard(registry_mutex);
    const int key = CheckedRadiaObject(Handle(token)).key;
    radia::matlab::beam::TrackReferenceOrbit3DCommand(key, nlhs, out, nrhs, in);
}

void BeamOrbitToPlane(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "radia_mex('beam.orbit.track_reference_to_plane', field, config)");
    if (!mxIsStruct(in[2]) || mxGetNumberOfElements(in[2]) != 1)
        BadArgument("orbit config must be a scalar struct");
    const auto field = Field(Handle(in[1]));
    const auto* object = mxGetField(in[2], 0, "radia_object");
    const std::lock_guard<std::mutex> guard(registry_mutex);
    const int key = object && !mxIsEmpty(object) ? CheckedRadiaObject(Handle(object)).key : -1;
    radia::matlab::beam::BeamTrackReferenceOrbitToPlane(field, key, nlhs, out, nrhs, in);
}
