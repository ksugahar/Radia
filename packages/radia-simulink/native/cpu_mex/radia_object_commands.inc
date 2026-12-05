RadiaObjectDependency CheckedRadiaObject(std::uint64_t handle) {
    const auto found = radia_object_registry.find(handle);
    if (found == radia_object_registry.end() || found->second.epoch != RadObjectRegistryEpoch())
        BadArgument("invalid or stale Radia object handle " + std::to_string(handle));
    return found->second;
}

template <class Create>
mxArray* RegisterRadiaObject(Create create, const char* error) {
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto handle = next_handle++;
    auto node = radia_object_registry.emplace(handle, RadiaObjectDependency{0, 0}).first;
    int key = 0;
    try {
        if (create(&key) > 0 || key <= 0)
            BadArgument(error);
    } catch (...) {
        radia_object_registry.erase(node);
        throw;
    }
    node->second = {key, RadObjectRegistryEpoch(), handle};
    *mxGetUint64s(result.get()) = handle;
    mexLock();
    return result.release();
}

void RadiaObjectRecCur(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "ObjRecCur requires center, dimensions and current density");
    auto center = FixedRealVector(in[1], 3, "center");
    auto lengths = FixedRealVector(in[2], 3, "dimensions");
    auto current = FixedRealVector(in[3], 3, "current_density");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (!std::all_of(center.begin(), center.end(), finite)
        || !std::all_of(current.begin(), current.end(), finite)
        || !std::all_of(lengths.begin(), lengths.end(), [&](double value) {
               return finite(value) && value > 0;
           }))
        BadArgument("ObjRecCur needs finite coordinates and positive dimensions");

    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjRecCur(key, center.data(), lengths.data(), current.data()) != 0;
    }, "Radia could not construct the rectangular current source");
}

char RadiaGeometryAxis(const mxArray* input) {
    const auto axis = Text(input, "axis");
    if (axis.size() != 1 || axis.find_first_not_of("xyzXYZ") != std::string::npos)
        BadArgument("axis must be x, y, or z");
    return axis.front();
}

bool AllFinite(const std::vector<double>& values);

std::vector<double> RadiaPolygonCoordinates(const mxArray* polygon) {
    if (!mxIsDouble(polygon) || mxIsSparse(polygon) || mxIsComplex(polygon)
        || mxGetNumberOfDimensions(polygon) != 2 || mxGetM(polygon) < 3 || mxGetN(polygon) != 2)
        BadArgument("polygon must be a real N-by-2 matrix with at least three rows");
    if (mxGetM(polygon) > INT_MAX / 2)
        BadArgument("too many polygon coordinates");
    auto coordinates = radia::matlab::read_row_major(polygon);
    if (!AllFinite(coordinates))
        BadArgument("polygon coordinates must be finite");
    return coordinates;
}

void RadiaExtrudedPolygon(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 6, nlhs, 1, "ObjThckPgn requires center, length, polygon, axis and magnetization");
    const double center = Scalar(in[1], "center");
    const double length = Scalar(in[2], "length");
    auto coordinates = RadiaPolygonCoordinates(in[3]);
    const int vertices = static_cast<int>(coordinates.size() / 2);
    const char axis = RadiaGeometryAxis(in[4]);
    auto magnetization = FixedRealVector(in[5], 3, "magnetization");
    if (length <= 0 || !AllFinite(magnetization))
        BadArgument("ObjThckPgn requires positive length and finite magnetization");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjThckPgn(key, center, length, coordinates.data(), vertices, axis, magnetization.data());
    }, "Radia could not construct the extruded polygon");
}

void RadiaArcPolygon(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 8, nlhs, 1, "ObjArcPgnMag requires center, axis, profile, angles, segments, symmetry and magnetization");
    auto center = FixedRealVector(in[1], 2, "center");
    const char axis = RadiaGeometryAxis(in[2]);
    auto profile = RadiaPolygonCoordinates(in[3]);
    const int vertices = static_cast<int>(profile.size() / 2);
    auto angles = FixedRealVector(in[4], 2, "angles");
    const int segments = PositiveInteger(in[5], "segments");
    const auto symmetry = Text(in[6], "symmetry");
    auto magnetization = FixedRealVector(in[7], 3, "magnetization");
    if (!AllFinite(center) || !AllFinite(angles) || !AllFinite(magnetization))
        BadArgument("ObjArcPgnMag requires finite center, angles and magnetization");
    if (symmetry != "sym" && symmetry != "SYM" && symmetry != "nosym" && symmetry != "NOSYM")
        BadArgument("ObjArcPgnMag symmetry must be sym or nosym");

    for (int row = 0; row < vertices; ++row) {
        const int next = (row + 1) % vertices;
        if (profile[2 * row] == 0.0 && profile[2 * next] == 0.0)
            BadArgument("ObjArcPgnMag profile edge " + std::to_string(row + 1) + "-"
                + std::to_string(next + 1)
                + " lies on the rotation axis and is rejected due to the shared SetArcPolygon defect");
    }
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjArcPgnMag(key, center.data(), axis, profile.data(), vertices, angles.data(),
                               segments, symmetry.front(), magnetization.data());
    }, "Radia could not construct the arc polygon magnet");
}

template <auto Create>
void RadiaCurvedCurrent(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 9, nlhs, 1, "curved current requires center, radii, angles or lengths, height, segments, mode, axis and current density");
    auto center = FixedRealVector(in[1], 3, "center");
    auto radii = FixedRealVector(in[2], 2, "radii");
    auto geometry = FixedRealVector(in[3], 2, "angles or lengths");
    const double height = Scalar(in[4], "height");
    const int segments = PositiveInteger(in[5], "segments");
    const auto mode = Text(in[6], "segmentation");
    const char axis = RadiaGeometryAxis(in[7]);
    const double current = Scalar(in[8], "current density");
    if (!AllFinite(center) || !AllFinite(radii) || !AllFinite(geometry) || height <= 0)
        BadArgument("curved current requires finite geometry and positive height");
    if (mode.empty() || std::string_view("mMaA").find(mode.front()) == std::string_view::npos)
        BadArgument("segmentation must be manual or automatic");

    out[0] = RegisterRadiaObject([&](int* key) {
        return Create(key, center.data(), radii.data(), geometry.data(), height,
                      segments, mode.front(), axis, current);
    }, "Radia could not construct the curved current source");
}

void RadiaCylinder(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 7, nlhs, 1, "ObjCylMag requires center, radius, height, segments, axis and magnetization");
    auto center = FixedRealVector(in[1], 3, "center");
    const double radius = Scalar(in[2], "radius");
    const double height = Scalar(in[3], "height");
    const int segments = PositiveInteger(in[4], "segments");
    const char axis = RadiaGeometryAxis(in[5]);
    auto magnetization = FixedRealVector(in[6], 3, "magnetization");
    const auto finite = [](double value) { return std::isfinite(value); };
    if (radius <= 0 || height <= 0 || segments < 3
        || !std::all_of(center.begin(), center.end(), finite)
        || !std::all_of(magnetization.begin(), magnetization.end(), finite))
        BadArgument("ObjCylMag requires positive dimensions, at least three segments and finite vectors");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjCylMag(key, center.data(), radius, height, segments, axis, magnetization.data());
    }, "Radia could not construct the cylindrical magnet");
}

void RadiaObjectFilament(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "ObjFlmCur requires points and current");
    const auto* points = in[1];
    if (!mxIsDouble(points) || mxIsSparse(points) || mxIsComplex(points)
        || mxGetNumberOfDimensions(points) != 2 || mxGetN(points) != 3 || mxGetM(points) < 2)
        BadArgument("points must be a real N-by-3 matrix with at least two rows");
    const auto rows = mxGetM(points);
    const int count = MatrixDimension(rows, "point count");
    if (count > INT_MAX / 3)
        BadArgument("too many filament coordinates");
    const double current = Scalar(in[2], "current");
    const auto* coordinates = mxGetDoubles(points);
    std::vector<double> interleaved(3 * rows);
    for (std::size_t row = 0; row < rows; ++row) {
        for (std::size_t col = 0; col < 3; ++col) {
            const double coordinate = coordinates[row + col * rows];
            if (!std::isfinite(coordinate))
                BadArgument("filament coordinates must be finite");
            interleaved[3 * row + col] = coordinate;
        }
    }
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadObjFlmCur(key, interleaved.data(), count, current);
    }, "Radia could not construct the filament current");
}

template <bool IsCurrent, std::size_t FaceCount>
mxArray* RadiaPolyhedralObject(int nlhs, int nrhs, const mxArray** in, int vertex_count,
                              int* faces, int (&lengths)[FaceCount]) {
    CheckArity(nrhs, 3, nlhs, 1, "polyhedron requires vertices and a source vector");
    const auto* vertices = in[1];
    if (!mxIsDouble(vertices) || mxIsSparse(vertices) || mxIsComplex(vertices)
        || mxGetNumberOfDimensions(vertices) != 2
        || mxGetM(vertices) != static_cast<mwSize>(vertex_count) || mxGetN(vertices) != 3)
        BadArgument("vertices must be a real " + std::to_string(vertex_count) + "-by-3 matrix");
    auto coordinates = radia::matlab::read_row_major(vertices);
    auto source = FixedRealVector(in[2], 3, "source");
    if (!AllFinite(coordinates) || !AllFinite(source))
        BadArgument("polyhedron coordinates and source must be finite");

    double zero[3] = {};
    double magnetization_gradient[9] = {};
    double current_gradient[9] = {};
    return RegisterRadiaObject([&](int* key) {
        return RadObjPolyhdr(key, coordinates.data(), vertex_count, faces, lengths, static_cast<int>(FaceCount),
                            IsCurrent ? zero : source.data(), magnetization_gradient,
                            IsCurrent ? source.data() : zero, current_gradient);
    }, "Radia could not construct the polyhedron");
}

template <bool IsCurrent>
void RadiaTetrahedralObject(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 3, 2, 1, 2, 4, 2, 3, 4, 3, 1, 4};
    int lengths[] = {3, 3, 3, 3};
    out[0] = RadiaPolyhedralObject<IsCurrent>(nlhs, nrhs, in, 4, faces, lengths);
}

void RadiaHexahedron(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 2, 3, 4, 2, 6, 7, 3, 1, 5, 6, 2,
                   1, 4, 8, 5, 3, 7, 8, 4, 5, 8, 7, 6};
    int lengths[] = {4, 4, 4, 4, 4, 4};
    out[0] = RadiaPolyhedralObject<false>(nlhs, nrhs, in, 8, faces, lengths);
}

void RadiaWedge(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 3, 2, 4, 5, 6, 1, 2, 5, 4, 2, 3, 6, 5, 3, 1, 4, 6};
    int lengths[] = {3, 3, 4, 4, 4};
    out[0] = RadiaPolyhedralObject<false>(nlhs, nrhs, in, 6, faces, lengths);
}

void RadiaPyramid(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    int faces[] = {1, 4, 3, 2, 1, 2, 5, 2, 3, 5, 3, 4, 5, 4, 1, 5};
    int lengths[] = {4, 3, 3, 3, 3};
    out[0] = RadiaPolyhedralObject<false>(nlhs, nrhs, in, 5, faces, lengths);
}

void RadiaObjectSetMagnetization(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 0, "ObjSetM requires an object handle and magnetization");
    auto magnetization = FixedRealVector(in[2], 3, "magnetization");
    if (!std::all_of(magnetization.begin(), magnetization.end(),
                     [](double value) { return std::isfinite(value); }))
        BadArgument("magnetization must be finite");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    if (RadObjSetM(object.key, magnetization.data()) > 0)
        BadArgument("Radia could not set object magnetization");
}

void RadiaObjectMagnetization(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjM requires one Radia object handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    RadDoubleResultClear();
    struct ClearResult {
        ~ClearResult() { RadDoubleResultClear(); }
    } clear_result;
    int shape[21] = {};
    if (RadObjM(nullptr, shape, object.key) > 0 || object.epoch != RadObjectRegistryEpoch()
        || shape[0] != 3 || shape[1] != 3 || shape[2] != 2 || shape[3] < 0)
        BadArgument("Radia returned an invalid magnetization result shape");
    const int count = shape[3];
    const auto* pairs = RadObjMResultView(count);
    if (count > 0 && !pairs)
        BadArgument("Radia magnetization result does not match its reported size");

    const char* fields[] = {"center", "magnetization"};
    const auto destroy = &mxDestroyArray;
    std::unique_ptr<mxArray, decltype(destroy)> result(mxCreateStructMatrix(1, 1, 2, fields), destroy);
    std::unique_ptr<mxArray, decltype(destroy)> centers(mxCreateDoubleMatrix(count, 3, mxREAL), destroy);
    std::unique_ptr<mxArray, decltype(destroy)> magnetizations(mxCreateDoubleMatrix(count, 3, mxREAL), destroy);
    radia::matlab::write_interleaved_vector_pairs(pairs, centers.get(), magnetizations.get());
    mxSetField(result.get(), 0, "center", centers.release());
    mxSetField(result.get(), 0, "magnetization", magnetizations.release());
    out[0] = result.release();
}

void RadiaObjectField(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "Fld requires an object handle, field type and observation points");
    auto field = Text(in[2], "field type");
    std::string selector = field;
    std::transform(selector.begin(), selector.end(), selector.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    const std::string_view vectors = "bham";
    const bool vector_field = selector.size() == 1 && vectors.find(selector[0]) != std::string_view::npos;
    const bool component = selector.size() == 2 && vectors.find(selector[0]) != std::string_view::npos
        && std::string_view("xyz").find(selector[1]) != std::string_view::npos;
    if (!vector_field && !component && selector != "phi" && selector != "p")
        BadArgument("Fld requires b, h, a, m, phi or a vector component such as bz");
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(in[3], rows, cols, "points");
    if (cols != 3 || rows == 0 || rows > INT_MAX / 3 || !AllFinite(points))
        BadArgument("Fld points must be a nonempty finite N-by-3 matrix");

    const auto token = Handle(in[1]);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(token);
    const int n_points = static_cast<int>(rows);
    const int width = vector_field ? 3 : 1;
    std::vector<double> values(rows * width);
    int status = 0;
    if (rows > 1 && (field == "b" || field == "h")) {
        std::vector<double> other(values.size());
        double* b = field == "b" ? values.data() : other.data();
        double* h = field == "h" ? values.data() : other.data();
        status = RadFldBatch(b, h, n_points, points.data(), object.key);
    } else if (rows > 1 && field == "a") {
        status = RadFldA(values.data(), n_points, points.data(), object.key);
    } else if (rows > 1 && field == "phi") {
        status = RadFldPhi(values.data(), n_points, points.data(), object.key);
    } else {
        if (selector == "phi")
            field = "p";
        for (int i = 0; i < n_points; ++i) {
            std::array<double, 6> value{};
            int count = 0;
            status = RadFld(value.data(), &count, object.key, field.data(), points.data() + 3*i, 1);
            if (status > 0 || count != width || object.epoch != RadObjectRegistryEpoch())
                BadArgument("Radia returned an invalid object field result");
            std::copy_n(value.begin(), width, values.begin() + width*i);
        }
    }
    if (status > 0 || object.epoch != RadObjectRegistryEpoch())
        BadArgument("Radia could not evaluate the object field");
    out[0] = mxCreateDoubleMatrix(rows, width, mxREAL);
    radia::matlab::write_row_major(values, out[0]);
}

void RadiaForceRectangle(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "FldFrcShpRtg requires center and dimensions");
    auto center = FixedRealVector(in[1], 3, "center");
    auto dimensions = FixedRealVector(in[2], 2, "dimensions");
    if (!std::all_of(center.begin(), center.end(),
                     [](double value) { return std::isfinite(value); })
        || !std::all_of(dimensions.begin(), dimensions.end(),
                       [](double value) { return std::isfinite(value) && value > 0; }))
        BadArgument("FldFrcShpRtg requires a finite center and positive finite dimensions");

    out[0] = RegisterRadiaObject([&](int* key) {
        return RadFldFrcShpRtg(key, center.data(), dimensions.data());
    }, "Radia could not construct the rectangular force surface");
}

void RadiaFieldForce(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "FldFrc requires source and shape handles");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateDoubleMatrix(1, 3, mxREAL), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto source = CheckedRadiaObject(Handle(in[1]));
    const auto shape = CheckedRadiaObject(Handle(in[2]));
    int count = 0;
    auto* force = mxGetDoubles(result.get());
    if (RadFldFrc(force, &count, source.key, shape.key) > 0
        || source.epoch != RadObjectRegistryEpoch() || count != 3
        || !std::all_of(force, force + 3, [](double value) { return std::isfinite(value); }))
        BadArgument("Radia could not compute a finite three-component force");
    out[0] = result.release();
}

template <bool IsList>
void RadiaFieldOnLine(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, IsList ? 8 : 6, nlhs, 1, "field-on-line arguments do not match the command");
    auto field = Text(in[IsList ? 2 : 3], "field");
    auto first = FixedRealVector(in[IsList ? 3 : 4], 3, "first point");
    auto last = FixedRealVector(in[IsList ? 4 : 5], 3, "last point");
    if (!AllFinite(first) || !AllFinite(last))
        BadArgument("line endpoints must be finite");

    int points = 1;
    double start = 0.0;
    std::string mode;
    if constexpr (IsList) {
        points = PositiveInteger(in[5], "point count");
        mode = Text(in[6], "argument mode");
        std::transform(mode.begin(), mode.end(), mode.begin(),
                       [](unsigned char value) { return static_cast<char>(std::tolower(value)); });
        start = Scalar(in[7], "start");
        if (mode != "arg" && mode != "noarg")
            BadArgument("argument mode must be arg or noarg");
        if (points > INT_MAX / 46 || field.size() > 15)
            BadArgument("field-on-line request exceeds the native output index range");
    } else {
        mode = Text(in[2], "integration mode");
        std::transform(mode.begin(), mode.end(), mode.begin(),
                       [](unsigned char value) { return static_cast<char>(std::tolower(value)); });
        if (mode != "fin" && mode != "inf")
            BadArgument("integration mode must be fin or inf");
        if (first == last)
            BadArgument("field integral requires distinct endpoints");
        if (field.size() > 15 || (!field.empty()
            && std::string_view("xXyYzZ").find(field.front()) != std::string_view::npos))
            BadArgument("field integral selector must use a field prefix before the first component");
    }

    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    RadDoubleResultClear();
    struct ClearResult {
        ~ClearResult() { RadDoubleResultClear(); }
    } clear_result;
    int count = 0;
    int status = 0;
    if constexpr (IsList) {
        status = RadFldLst(nullptr, &count, object.key, field.data(), first.data(),
                           last.data(), points, mode.data(), start);
    } else {
        status = RadFldInt(nullptr, &count, object.key, mode.data(), field.data(),
                           first.data(), last.data());
    }
    if (status > 0 || object.epoch != RadObjectRegistryEpoch() || count <= 0)
        BadArgument("Radia returned an invalid field-on-line result");
    int columns = 0, rows = 0;
    const auto* data = RadDoubleResultView(static_cast<std::uint64_t>(count), &columns, &rows);
    if (!data || columns <= 0 || rows <= 0 || count % rows != 0 || count / rows != columns)
        BadArgument("Radia field-on-line result does not match the reported size");
    out[0] = mxCreateDoubleMatrix(rows, columns, mxREAL);
    radia::matlab::write_row_major(data, out[0]);
}

void RadiaObjectDuplicate(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "ObjDpl requires a Radia object handle and an option");
    auto option = Text(in[2], "option");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto source = CheckedRadiaObject(Handle(in[1]));
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto token = next_handle++;
    auto node = radia_object_registry.emplace(token, RadiaObjectDependency{0, 0}).first;
    int key = 0;
    if (RadObjDpl(&key, source.key, option.data()) > 0 || key <= 0) {
        radia_object_registry.erase(node);
        BadArgument("Radia could not duplicate the object");
    }
    node->second = {key, RadObjectRegistryEpoch(), token};
    *mxGetUint64s(result.get()) = token;
    mexLock();
    out[0] = result.release();
}

void RadiaTranslation(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "TrfTrsl requires a displacement");
    auto displacement = FixedRealVector(in[1], 3, "displacement");
    if (!AllFinite(displacement))
        BadArgument("displacement must be finite");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadTrfTrsl(key, displacement.data());
    }, "Radia could not construct the translation");
}

void RadiaRotation(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "TrfRot requires a point, axis, and angle");
    auto point = FixedRealVector(in[1], 3, "point");
    auto axis = FixedRealVector(in[2], 3, "axis");
    const double angle = Scalar(in[3], "angle");
    if (!AllFinite(point) || !AllFinite(axis)
        || std::none_of(axis.begin(), axis.end(), [](double value) { return value != 0; }))
        BadArgument("TrfRot requires a finite point and a finite nonzero axis");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadTrfRot(key, point.data(), axis.data(), angle);
    }, "Radia could not construct the rotation");
}

void RadiaInversion(int nlhs, mxArray** out, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 1, "TrfInv requires no arguments");
    out[0] = RegisterRadiaObject(RadTrfInv, "Radia could not construct the field inversion");
}

template <auto Transform>
void RadiaTransformInPlace(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "operation requires two Radia handles");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto original = CheckedRadiaObject(Handle(in[1]));
    const auto transform = CheckedRadiaObject(Handle(in[2]));
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        Uint64Output(original.token), &mxDestroyArray);
    int result_key = 0;
    if (Transform(&result_key, original.key, transform.key) > 0
        || original.epoch != RadObjectRegistryEpoch() || result_key != original.key)
        BadArgument("Radia could not update the original handle in place");
    out[0] = result.release();
}

void RadiaLinearMaterial(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    if ((nrhs != 2 && nrhs != 3) || nlhs != 1)
        BadArgument("MatLin requires permeability and an optional easy axis");
    const auto permeability = RealVector(in[1], "permeability");
    if (!AllFinite(permeability)
        || std::any_of(permeability.begin(), permeability.end(), [](double value) { return value < 1; }))
        BadArgument("relative permeability must be finite and at least one");
    if (permeability.size() == 1) {
        out[0] = RegisterRadiaObject([&](int* key) {
            return RadMatLinIso(key, permeability[0] - 1.0);
        }, "Radia could not construct the isotropic material");
        return;
    }
    if (permeability.size() != 2 || nrhs != 3)
        BadArgument("anisotropic permeability requires two entries and an easy axis");
    auto axis = FixedRealVector(in[2], 3, "easy axis");
    if (!AllFinite(axis))
        BadArgument("easy axis must be finite");
    double susceptibility[] = {permeability[0] - 1.0, permeability[1] - 1.0};
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatLinAniso(key, susceptibility, axis.data());
    }, "Radia could not construct the anisotropic material");
}

void RadiaPermanentMaterial(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "MatPM requires remanence, coercivity and an easy axis");
    const double remanence = Scalar(in[1], "remanence");
    const double coercivity = Scalar(in[2], "coercivity");
    auto axis = FixedRealVector(in[3], 3, "easy axis");
    if (!AllFinite(axis))
        BadArgument("easy axis must be finite");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatPM(key, remanence, coercivity, axis.data());
    }, "Radia could not construct the permanent magnet material");
}

void RadiaIsotropicFormula(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "MatSatIsoFrm requires a matrix of formula terms");
    std::size_t rows = 0, cols = 0;
    auto coefficients = RealMatrix(in[1], rows, cols, "formula terms");
    if (cols != 2 || rows > 3 || !AllFinite(coefficients))
        BadArgument("formula terms must be finite, with at most three rows and two columns");
    coefficients.resize(6, 0.0);
    auto* values = coefficients.data();
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatSatIsoFrm(key, values, values + 2, values + 4);
    }, "Radia could not construct the isotropic saturation formula");
}

template <bool Laminated>
void RadiaMaterialTable(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, Laminated ? 4 : 2, nlhs, 1, "material table requires samples and laminated tables also require packing and normal");
    std::size_t sample_count = 0, columns = 0;
    auto table = RealMatrix(in[1], sample_count, columns, "material samples");
    if (columns != 2 || sample_count == 0 || !AllFinite(table))
        BadArgument("material samples must be a nonempty finite N-by-2 matrix");
    const int rows = MatrixDimension(sample_count, "material sample count");
    if constexpr (Laminated) {
        const double packing = Scalar(in[2], "packing");
        auto normal = FixedRealVector(in[3], 3, "normal");
        if (rows < 4 || !AllFinite(normal))
            BadArgument("laminated material requires at least four samples and a finite normal");
        out[0] = RegisterRadiaObject([&](int* key) {
            return RadMatSatLamTab(key, table.data(), rows, packing, normal.data());
        }, "Radia could not construct the laminated material table");
    } else {
        out[0] = RegisterRadiaObject([&](int* key) {
            return RadMatSatIsoTab(key, table.data(), rows);
        }, "Radia could not construct the isotropic material table");
    }
}

void RadiaLaminatedFormula(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 6, nlhs, 1, "MatSatLamFrm requires three terms, packing and a normal");
    auto first = FixedRealVector(in[1], 2, "first term");
    auto second = FixedRealVector(in[2], 2, "second term");
    auto third = FixedRealVector(in[3], 2, "third term");
    const double packing = Scalar(in[4], "packing");
    auto normal = FixedRealVector(in[5], 3, "normal");
    if (!AllFinite(first) || !AllFinite(second) || !AllFinite(third) || !AllFinite(normal))
        BadArgument("formula terms and normal must be finite");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatSatLamFrm(key, first.data(), second.data(), third.data(), packing, normal.data());
    }, "Radia could not construct the laminated saturation formula");
}

void RadiaAnisotropicFormula(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 1, "MatSatAniso requires parallel and perpendicular coefficients");
    auto parallel = RealVector(in[1], "parallel coefficients");
    auto perpendicular = RealVector(in[2], "perpendicular coefficients");
    const int npar = MatrixDimension(parallel.size(), "parallel coefficient count");
    const int nper = MatrixDimension(perpendicular.size(), "perpendicular coefficient count");
    if (!AllFinite(parallel) || !AllFinite(perpendicular)
        || (nper != 1 && nper != 7) || (npar != 8 && npar != 11 && !(npar == 1 && nper == 7)))
        BadArgument("unsupported anisotropic material coefficient lengths or nonfinite coefficients");
    out[0] = RegisterRadiaObject([&](int* key) {
        return RadMatSatAniso(key, parallel.data(), npar, perpendicular.data(), nper);
    }, "Radia could not construct the anisotropic saturation formula");
}

void RadiaEvaluateMaterial(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 4, nlhs, 1, "MatMvsH requires a material or object, a component selector, and a field");
    auto selector = Text(in[2], "component");
    auto field = FixedRealVector(in[3], 3, "field");
    if (!AllFinite(field))
        BadArgument("field must be finite");
    std::size_t components = selector.empty() ? 3 : 0;
    const std::string_view axes("xXyYzZ");
    for (std::size_t pos = 0; pos < selector.size(); ++pos) {
        if (axes.find(selector[pos]) != std::string_view::npos)
            ++components;
        else if ((selector[pos] == 'm' || selector[pos] == 'M')
            && (pos + 1 == selector.size() || axes.find(selector[pos + 1]) == std::string_view::npos))
            components += 3;
    }
    if (components == 0 || components > 3)
        BadArgument("MatMvsH selector must request one to three components (native buffer limit)");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateDoubleMatrix(1, components, mxREAL), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    int count = 0;
    if (RadMatMvsH(mxGetDoubles(result.get()), &count, object.key, selector.data(), field.data()) > 0
        || object.epoch != RadObjectRegistryEpoch() || count != static_cast<int>(components))
        BadArgument("Radia returned an invalid magnetization response");
    out[0] = result.release();
}

template <typename Value>
struct RadiaSolverOption {
    const char* name;
    int (*set)(int*, Value);
    int (*get)(Value*);
};

constexpr RadiaSolverOption<double> solver_scalar_options[] = {
    {"relax_param", RadSetRelaxParam, RadGetRelaxParam},
    {"hantila_alpha", RadSetHantilaAlpha, RadGetHantilaAlpha},
    {"hantila_relax", RadSetHantilaRelax, RadGetHantilaRelax},
};
constexpr RadiaSolverOption<int> solver_flag_options[] = {
    {"keep_magnetization", RadSetKeepMagnetization, RadGetKeepMagnetization},
    {"newton_method", RadSetNewtonMethod, RadGetNewtonMethod},
    {"b_input_newton", RadSetBInputNewton, RadGetBInputNewton},
    {"b_input_hantila", RadSetBInputHantila, RadGetBInputHantila},
};
constexpr const char* damping_flag_name = "newton_damping";
constexpr const char* damping_iterations_name = "newton_damping_max_iter";
constexpr const char* damping_omega_name = "newton_damping_min_omega";

void RadiaSetSolverConfig(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "SolverConfig requires a scalar options struct");
    const auto* options = in[1];
    if (!mxIsStruct(options) || mxGetNumberOfElements(options) != 1)
        BadArgument("solver options must be a scalar struct");

    std::array<std::optional<double>, std::size(solver_scalar_options)> scalars;
    std::array<std::optional<int>, std::size(solver_flag_options)> flags;
    int damping = 1;
    int damping_iterations = 5;
    double damping_omega = 0.01;
    bool set_damping = false;
    for (int index = 0; index < mxGetNumberOfFields(options); ++index) {
        const std::string_view name(mxGetFieldNameByNumber(options, index));
        const auto* value = mxGetFieldByNumber(options, 0, index);
        if (!value)
            BadArgument("missing SolverConfig value for " + std::string(name));
        const auto scalar = std::find_if(std::begin(solver_scalar_options), std::end(solver_scalar_options),
            [&](const auto& option) { return name == option.name; });
        const auto flag = std::find_if(std::begin(solver_flag_options), std::end(solver_flag_options),
            [&](const auto& option) { return name == option.name; });
        if (scalar != std::end(solver_scalar_options)) {
            const double setting = Scalar(value, scalar->name);
            if (name == "relax_param" && (setting < 0 || setting > 1))
                BadArgument("relax_param must be between zero and one");
            scalars[scalar - std::begin(solver_scalar_options)] = setting;
        } else if (flag != std::end(solver_flag_options)) {
            flags[flag - std::begin(solver_flag_options)] = Boolean(value, flag->name);
        } else if (name == damping_flag_name) {
            damping = Boolean(value, damping_flag_name);
            set_damping = true;
        } else if (name == damping_iterations_name) {
            damping_iterations = PositiveInteger(value, damping_iterations_name);
            set_damping = true;
        } else if (name == damping_omega_name) {
            damping_omega = Scalar(value, damping_omega_name);
            if (damping_omega <= 0 || damping_omega >= 1)
                BadArgument("newton_damping_min_omega must be strictly between zero and one");
            set_damping = true;
        } else {
            BadArgument("unknown SolverConfig option: " + std::string(name));
        }
    }

    std::lock_guard<std::mutex> guard(registry_mutex);
    int result = 0;
    for (std::size_t index = 0; index < scalars.size(); ++index)
        if (scalars[index] && solver_scalar_options[index].set(&result, *scalars[index]) > 0)
            BadArgument("could not set " + std::string(solver_scalar_options[index].name));
    for (std::size_t index = 0; index < flags.size(); ++index)
        if (flags[index] && solver_flag_options[index].set(&result, *flags[index]) > 0)
            BadArgument("could not set " + std::string(solver_flag_options[index].name));
    if (set_damping && RadSetNewtonDamping(&result, damping, damping_iterations, damping_omega) > 0)
        BadArgument("could not set Newton damping");
}

void RadiaGetSolverConfig(int nlhs, mxArray** out, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 1, "GetSolverConfig requires no arguments");
    const char* names[] = {
        "relax_param", "hantila_alpha", "hantila_relax", "keep_magnetization",
        "newton_method", "b_input_newton", "b_input_hantila",
        damping_flag_name, damping_iterations_name, damping_omega_name
    };
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateStructMatrix(1, 1, static_cast<int>(std::size(names)), names), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    for (const auto& option : solver_scalar_options) {
        double value = 0;
        if (option.get(&value) > 0)
            BadArgument("could not read " + std::string(option.name));
        mxSetField(result.get(), 0, option.name, mxCreateDoubleScalar(value));
    }
    for (const auto& option : solver_flag_options) {
        int value = 0;
        if (option.get(&value) > 0)
            BadArgument("could not read " + std::string(option.name));
        mxSetField(result.get(), 0, option.name, mxCreateLogicalScalar(value != 0));
    }
    int damping = 0;
    int iterations = 0;
    double omega = 0;
    if (RadGetNewtonDampingStats(&damping, &iterations, &omega) > 0)
        BadArgument("could not read Newton damping");
    mxSetField(result.get(), 0, damping_flag_name, mxCreateLogicalScalar(damping != 0));
    mxSetField(result.get(), 0, damping_iterations_name, mxCreateDoubleScalar(iterations));
    mxSetField(result.get(), 0, damping_omega_name, mxCreateDoubleScalar(omega));
    out[0] = result.release();
}

void RadiaSolveStatistics(int nlhs, mxArray** out, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 1, "GetSolveStats requires no arguments");
    double values[20] = {};
    int count = 0;
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        if (RadGetSolveStats(values, &count) > 0 || count < 0 || count > 20)
            BadArgument("Radia returned invalid solve statistics");
    }
    const char* names[] = {
        "t_matrix_build", "t_linear_solve", "linear_iterations", "nonl_iterations",
        "taskmanager_enabled", "num_threads", "t_lu_decomp", "t_hmatrix_build",
        "t_moment_fieldgrad", "t_moment_system_build"
    };
    constexpr int indices[] = {0, 1, 2, 3, 4, 5, 6, 7, 10, 11};
    out[0] = mxCreateStructMatrix(1, 1, static_cast<int>(std::size(names)), names);
    for (int field = 0; field < static_cast<int>(std::size(indices)); ++field) {
        const int index = indices[field];
        auto* value = index < count
            ? (index == 4 ? mxCreateLogicalScalar(values[index] > 0.5) : mxCreateDoubleScalar(values[index]))
            : mxCreateDoubleMatrix(0, 0, mxREAL);
        mxSetFieldByNumber(out[0], 0, field, value);
    }
}

void RadiaObjectVolume(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjGeoVol requires one Radia object handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    double volume = 0.;
    if (RadObjGeoVol(&volume, object.key) > 0)
        BadArgument("Radia could not compute the object volume");
    out[0] = mxCreateDoubleScalar(volume);
}

void RadiaObjectDegreesOfFreedom(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjDegFre requires one Radia object handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    int count = 0;
    if (RadObjDegFre(&count, object.key) > 0)
        BadArgument("Radia could not compute the degree-of-freedom count");
    out[0] = mxCreateDoubleScalar(count);
}

void RadiaObjectScaleCurrent(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 0, "ObjScaleCur requires an object handle and a scale");
    const double scale = Scalar(in[2], "scale");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(Handle(in[1]));
    if (RadObjScaleCur(object.key, scale) > 0)
        BadArgument("Radia could not scale the object current");
}

void RadiaObjectContainer(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjCnt requires a uint64 array of object handles");
    const auto handles = HandleVector(in[1], "objects");
    std::vector<int> keys;
    keys.reserve(handles.size());
    const int count = MatrixDimension(handles.size(), "objects");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(Uint64Output(0), &mxDestroyArray);
    std::lock_guard<std::mutex> guard(registry_mutex);
    for (const auto handle : handles)
        keys.push_back(CheckedRadiaObject(handle).key);
    if (next_handle == 0)
        throw std::overflow_error("Native handle namespace exhausted");
    const auto token = next_handle++;
    auto node = radia_object_registry.emplace(token, RadiaObjectDependency{0, 0}).first;
    int key = 0;
    if (RadObjCnt(&key, keys.data(), count) > 0 || key <= 0) {
        radia_object_registry.erase(node);
        BadArgument("Radia could not construct the container");
    }
    node->second = {key, RadObjectRegistryEpoch(), token};
    *mxGetUint64s(result.get()) = token;
    mexLock();
    out[0] = result.release();
}

void RadiaObjectContainerAdd(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 3, nlhs, 0, "ObjAddToCnt requires a container handle and a uint64 array of object handles");
    const auto handles = HandleVector(in[2], "objects");
    const int count = MatrixDimension(handles.size(), "objects");
    std::vector<int> keys;
    keys.reserve(handles.size());
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto container = CheckedRadiaObject(Handle(in[1]));
    for (const auto handle : handles)
        keys.push_back(CheckedRadiaObject(handle).key);
    if (!RadObjCntCanAdd(container.key, keys.data(), count))
        BadArgument("ObjAddToCnt requires a Radia container and cannot create a membership cycle");
    if (RadObjAddToCnt(container.key, keys.data(), count) > 0)
        BadArgument("Radia could not add objects to the container");
}

void RadiaObjectContainerSize(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjCntSize requires one container handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto container = CheckedRadiaObject(Handle(in[1]));
    const int size = RadObjCntBorrowMembers(container.key, nullptr, 0);
    if (size < 0)
        BadArgument("Radia could not inspect the container");
    out[0] = mxCreateDoubleScalar(size);
}

void RadiaObjectContainerMembers(int nlhs, mxArray** out, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 1, "ObjCntStuf requires one container handle");
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto container = CheckedRadiaObject(Handle(in[1]));
    const int size = RadObjCntBorrowMembers(container.key, nullptr, 0);
    if (size < 0)
        BadArgument("Radia could not inspect the container");
    std::unique_ptr<mxArray, decltype(&mxDestroyArray)> result(
        mxCreateNumericMatrix(1, size, mxUINT64_CLASS, mxREAL), &mxDestroyArray);
    auto* tokens = mxGetUint64s(result.get());
    std::vector<int> aliases(static_cast<std::size_t>(size));
    int registered = 0;
    try {
        for (; registered < size; ++registered) {
            if (next_handle == 0)
                throw std::overflow_error("Native handle namespace exhausted");
            const auto token = next_handle++;
            radia_object_registry.emplace(token, RadiaObjectDependency{0, 0});
            tokens[registered] = token;
        }
        if (size != 0 && RadObjCntBorrowMembers(container.key, aliases.data(), size) != size)
            BadArgument("Radia could not borrow the container members");
    } catch (...) {
        for (int i = 0; i < registered; ++i)
            radia_object_registry.erase(tokens[i]);
        throw;
    }
    for (int i = 0; i < size; ++i) {
        radia_object_registry.at(tokens[i]) = {aliases[i], container.epoch, tokens[i], container.token};
        mexLock();
    }
    out[0] = result.release();
}

void RequireUnreferencedRadiaObject(RadiaObjectDependency object) {
    const auto check = [&](const auto& registry, const char* type) {
        for (const auto& entry : registry)
            for (const auto& dependency : entry.second->radia_dependencies)
                if (dependency.token == object.token)
                    BadArgument(std::string("Radia object is retained by ") + type + " handle "
                                + std::to_string(entry.first));
    };
    check(coefficient_registry, "NGSolve coefficient");
    check(linear_form_registry, "NGSolve linear form");
    check(bilinear_form_registry, "NGSolve bilinear form");
}

void DeleteRadiaObject(RadiaObjectDependency object) {
    int result = 0;
    if (RadUtiDel(&result, object.key) != 0)
        BadArgument("Radia could not delete object key " + std::to_string(object.key));
}

void RadiaObjectDelete(int nlhs, mxArray**, int nrhs, const mxArray** in) {
    CheckArity(nrhs, 2, nlhs, 0, "UtiDel requires one Radia object handle");
    const auto handle = Handle(in[1]);
    std::lock_guard<std::mutex> guard(registry_mutex);
    const auto object = CheckedRadiaObject(handle);
    RequireUnreferencedRadiaObject(object);
    for (const auto& entry : radia_object_registry)
        if (entry.second.borrowed_from == handle)
            BadArgument("Radia object is retained by borrowed handle " + std::to_string(entry.first));
    DeleteRadiaObject(object);
    radia_object_registry.erase(handle);
    mexUnlock();
}

void RadiaObjectDeleteAll(int nlhs, mxArray**, int nrhs, const mxArray**) {
    CheckArity(nrhs, 1, nlhs, 0, "UtiDelAll takes no arguments");
    std::lock_guard<std::mutex> guard(registry_mutex);
    for (const auto& entry : radia_object_registry)
        if (entry.second.epoch == RadObjectRegistryEpoch())
            RequireUnreferencedRadiaObject(entry.second);
    for (auto it = radia_object_registry.begin(); it != radia_object_registry.end();) {
        if (it->second.epoch == RadObjectRegistryEpoch())
            DeleteRadiaObject(it->second);
        it = radia_object_registry.erase(it);
        mexUnlock();
    }
}
