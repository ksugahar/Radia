void NGSolveRadiaFieldCreate(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 9, nlhs, 1,
        "handle = radia_mex('ngsolve.radia_field.create', object, field_type, "
        "origin, u_axis, v_axis, w_axis, precision, units)");
    std::optional<double> precision;
    if (!mxIsEmpty(prhs[7])) precision = Scalar(prhs[7], "precision");
    const auto token = Handle(prhs[1]);
    RadiaObjectDependency object;
    {
        std::lock_guard<std::mutex> guard(registry_mutex);
        object = CheckedRadiaObject(token);
    }
    auto field = std::make_shared<
        radia::ngsolve_bridge::RadiaFieldCoefficient>(
            object.key, Text(prhs[2], "field_type"),
            OptionalVector3(prhs[3], "origin"),
            OptionalVector3(prhs[4], "u_axis"),
            OptionalVector3(prhs[5], "v_axis"),
            OptionalVector3(prhs[6], "w_axis"), precision,
            Text(prhs[8], "units"));
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(field), {object}));
}

void NGSolveRadiaFieldInfo(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "info = radia_mex('ngsolve.radia_field.info', handle)");
    const auto field = NGSolveRadiaField(Handle(prhs[1]));
    const char* fields[] = {"radia_obj", "field_type", "use_transform",
                            "has_precision", "precision", "memoize"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "radia_obj",
               Uint64Output(CoefficientDependencies(Handle(prhs[1])).front().token));
    mxSetField(plhs[0], 0, "field_type",
               TextOutput(field->FieldType().c_str()));
    mxSetField(plhs[0], 0, "use_transform",
               mxCreateLogicalScalar(field->UsesTransform()));
    mxSetField(plhs[0], 0, "has_precision",
               mxCreateLogicalScalar(field->Precision().has_value()));
    mxSetField(plhs[0], 0, "precision", mxCreateDoubleScalar(
        field->Precision().value_or(std::numeric_limits<double>::quiet_NaN())));
    mxSetField(plhs[0], 0, "memoize", mxCreateLogicalScalar(field->Memoizes()));
}

void NGSolveRadiaFieldSetMemoize(int nlhs, mxArray* plhs[], int nrhs,
                                const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
        "radia_mex('ngsolve.radia_field.set_memoize', handle, enabled)");
    NGSolveRadiaField(Handle(prhs[1]))->SetMemoize(Boolean(prhs[2], "enabled"));
}

void NGSolveRadiaFieldPrepareCache(int nlhs, mxArray* plhs[], int nrhs,
                                   const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
        "radia_mex('ngsolve.radia_field.prepare_cache', handle, points)");
    const auto field = NGSolveRadiaField(Handle(prhs[1]));
    std::size_t rows = 0, cols = 0;
    auto points = RealMatrix(prhs[2], rows, cols, "points");
    if (cols != 3)
        BadArgument("RadiaField cache points must have shape N-by-3");
    field->PrepareCache(points);
}

void NGSolveRadiaFieldClearCache(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
        "radia_mex('ngsolve.radia_field.clear_cache', handle)");
    NGSolveRadiaField(Handle(prhs[1]))->ClearCache();
}

void NGSolveRadiaFieldCacheStats(int nlhs, mxArray* plhs[], int nrhs,
                                 const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
        "stats = radia_mex('ngsolve.radia_field.cache_stats', handle)");
    const auto stats = NGSolveRadiaField(Handle(prhs[1]))->CacheStats();
    const char* fields[] = {"enabled", "size", "hits", "misses", "hit_rate"};
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "enabled", mxCreateLogicalScalar(stats.enabled));
    mxSetField(plhs[0], 0, "size", mxCreateDoubleScalar(stats.size));
    mxSetField(plhs[0], 0, "hits", mxCreateDoubleScalar(stats.hits));
    mxSetField(plhs[0], 0, "misses", mxCreateDoubleScalar(stats.misses));
    mxSetField(plhs[0], 0, "hit_rate", mxCreateDoubleScalar(stats.hit_rate));
}

void NGSolveRadiaFieldAsVoxelCoefficient(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 1,
        "coefficient = radia_mex('ngsolve.radia_field.as_voxel_coefficient', "
        "field_handle, mesh_handle, resolution)");
    const auto field = NGSolveRadiaField(Handle(prhs[1]));
    const auto& mesh = Mesh(Handle(prhs[2]));
    if (mesh.mesh->GetDimension() != 3 || mesh.mesh->GetNV() == 0)
        BadArgument("RadiaField voxelization requires a nonempty 3D mesh");
    std::array<double, 3> lower{
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity()};
    std::array<double, 3> upper{
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity(),
        -std::numeric_limits<double>::infinity()};
    for (std::size_t vertex = 0; vertex < mesh.mesh->GetNV(); ++vertex) {
        const auto point = mesh.mesh->GetPoint<3>(vertex);
        for (int component = 0; component < 3; ++component) {
            lower[component] = std::min(lower[component], point[component]);
            upper[component] = std::max(upper[component], point[component]);
        }
    }
    double maximum_extent = 0.0;
    for (int component = 0; component < 3; ++component)
        maximum_extent = std::max(
            maximum_extent, upper[component] - lower[component]);
    if (!(maximum_extent > 0.0))
        BadArgument("RadiaField voxel mesh has a degenerate bounding box");
    const double margin = 0.01 * maximum_extent;
    for (int component = 0; component < 3; ++component) {
        lower[component] -= margin;
        upper[component] += margin;
    }
    auto voxel = field->AsVoxelCoefficient(
        lower, upper, PositiveInteger(prhs[3], "resolution"));
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(voxel)));
}

void NGSolveGridFunctionVector(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "values = radia_mex('ngsolve.grid_function.vector', handle)");
    const auto& holder = GridFunction(Handle(prhs[1]));
    const int multidim = std::max(1, holder.gridfunction->GetMultiDim());
    const auto prototype = holder.gridfunction->GetVectorPtr(0);
    const std::size_t rows = prototype->Size();
    if (prototype->IsComplex()) {
        std::vector<Complex> values(rows * static_cast<std::size_t>(multidim));
        for (int component = 0; component < multidim; ++component) {
            const auto vector = holder.gridfunction->GetVectorPtr(component);
            const auto data = vector->FVComplex();
            if (data.Size() != rows)
                BadArgument("NGSolve GridFunction component sizes differ");
            for (std::size_t row = 0; row < rows; ++row)
                values[row * static_cast<std::size_t>(multidim) +
                       static_cast<std::size_t>(component)] = data[row];
        }
        plhs[0] = ComplexMatrixOutput(values, rows,
                                      static_cast<std::size_t>(multidim));
    } else {
        std::vector<double> values(rows * static_cast<std::size_t>(multidim));
        for (int component = 0; component < multidim; ++component) {
            const auto vector = holder.gridfunction->GetVectorPtr(component);
            const auto data = vector->FVDouble();
            if (data.Size() != rows)
                BadArgument("NGSolve GridFunction component sizes differ");
            for (std::size_t row = 0; row < rows; ++row)
                values[row * static_cast<std::size_t>(multidim) +
                       static_cast<std::size_t>(component)] = data[row];
        }
        plhs[0] = RealMatrixOutput(values, rows,
                                   static_cast<std::size_t>(multidim));
    }
}

void SetNGSolveGridFunctionVector(NGSolveGridFunctionHandle& holder,
                                  const mxArray* value) {
    std::size_t rows = 0;
    std::size_t cols = 0;
    const auto values = ComplexMatrix(value, rows, cols, "values");
    const int multidim = std::max(1, holder.gridfunction->GetMultiDim());
    const auto prototype = holder.gridfunction->GetVectorPtr(0);
    const std::size_t dof_count = prototype->Size();
    if (multidim == 1) {
        if (values.size() != dof_count)
            BadArgument("values must contain exactly the GridFunction DoF count");
    } else if (rows != dof_count || cols != static_cast<std::size_t>(multidim)) {
        BadArgument("values must have shape [dof_count, multidim]");
    }
    if (!prototype->IsComplex()) {
        for (const auto& value_item : values)
            if (value_item.imag() != 0.0)
                BadArgument("complex values cannot be assigned to a real GridFunction");
        for (int component = 0; component < multidim; ++component) {
            auto target = holder.gridfunction->GetVectorPtr(component)->FVDouble();
            for (std::size_t row = 0; row < dof_count; ++row) {
                const std::size_t index = multidim == 1
                    ? row
                    : row * static_cast<std::size_t>(multidim) +
                      static_cast<std::size_t>(component);
                target[row] = values[index].real();
            }
        }
    } else {
        for (int component = 0; component < multidim; ++component) {
            auto target = holder.gridfunction->GetVectorPtr(component)->FVComplex();
            for (std::size_t row = 0; row < dof_count; ++row) {
                const std::size_t index = multidim == 1
                    ? row
                    : row * static_cast<std::size_t>(multidim) +
                      static_cast<std::size_t>(component);
                target[row] = values[index];
            }
        }
    }
}

void NGSolveGridFunctionCreate(int nlhs, mxArray* plhs[], int nrhs,
                               const mxArray* prhs[]) {
    if ((nrhs < 4 || nrhs > 7) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.grid_function.create', "
            "vol_path, space, order [, nograds [, name [, complex]]])");
    const std::string path = VolPath(prhs[1]);
    const std::string space_name = Lowercase(Text(prhs[2], "space"));
    const int order = PositiveInteger(prhs[3], "order");
    const bool nograds = nrhs >= 5 ? Boolean(prhs[4], "nograds") : true;
    const std::string name = nrhs >= 6 ? Text(prhs[5], "name") : "gfu";
    const bool complex_space = nrhs >= 7 ? Boolean(prhs[6], "complex") : false;
    if (name.empty())
        BadArgument("name must not be empty");

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto mesh = std::make_shared<ngcomp::MeshAccess>(path);
    auto fespace = MakeNGSolveSpace(
        mesh, space_name, order, nograds, complex_space);
    fespace->Update();
    fespace->FinalizeUpdate();
    auto gridfunction = ngcomp::CreateGridFunction(
        fespace, name, ngcore::Flags());
    if (!gridfunction)
        BadArgument("NGSolve could not create the GridFunction");
    gridfunction->Update();
    auto holder = std::make_unique<NGSolveGridFunctionHandle>();
    holder->mesh = std::move(mesh);
    holder->fespace = std::move(fespace);
    holder->gridfunction = std::move(gridfunction);
    holder->space = space_name;
    holder->order = order;
    holder->nograds = nograds;
    plhs[0] = Uint64Output(RegisterGridFunction(std::move(holder)));
}

void NGSolveGridFunctionFromFESpace(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    if ((nrhs < 2 || nrhs > 3) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.grid_function.from_fespace', "
            "fespace_handle [, name])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string name = nrhs == 3 ? Text(prhs[2], "name") : "gfu";
    if (name.empty())
        BadArgument("name must not be empty");

    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto gridfunction = ngcomp::CreateGridFunction(
        space_holder.fespace, name, ngcore::Flags());
    if (!gridfunction)
        BadArgument("NGSolve could not create the GridFunction");
    gridfunction->Update();
    auto holder = std::make_unique<NGSolveGridFunctionHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->gridfunction = std::move(gridfunction);
    holder->space = space_holder.space;
    holder->order = space_holder.order;
    holder->nograds = space_holder.nograds;
    plhs[0] = Uint64Output(RegisterGridFunction(std::move(holder)));
}

void NGSolveLinearFormCreate(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 5) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.linear_form.create', "
            "fespace_handle, source [, value [, label]])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const std::string source_name = Lowercase(Text(prhs[2], "source"));
    const Complex source_value = nrhs >= 4
        ? ComplexScalar(prhs[3], "value")
        : Complex(1.0, 0.0);
    if (!space_holder.is_complex && source_value.imag() != 0.0)
        BadArgument("real NGSolve LinearForms do not accept a complex source value");
    const std::string label = nrhs == 5
        ? Text(prhs[4], "label")
        : "radia_matlab_linear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveLinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->source_name = source_name;
    holder->source_value = source_value;
    holder->label = label;
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_LinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveLinearIntegrator(
                holder->space, source_name, holder->mesh->GetDimension(),
                source_value, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_persistent_complex_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_LinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveLinearIntegrator(
                holder->space, source_name, holder->mesh->GetDimension(),
                source_value));
            ngstd::LocalHeap local_heap(
                NGSolveAssemblyHeapBytes(1 << 26),
                "radia_matlab_persistent_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->vector)
        BadArgument("NGSolve LinearForm did not produce a vector");
    plhs[0] = Uint64Output(RegisterLinearForm(std::move(holder)));
}

void NGSolveLinearFormCreateFromCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                                            const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.linear_form.create_from_coefficient', "
            "fespace_handle, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_coefficient_linear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveLinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->source_name = "coefficient";
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[2]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_LinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveCoefficientLinearIntegrator(
                holder->fespace, coefficient, holder->mesh->GetDimension(), true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_complex_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_LinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveCoefficientLinearIntegrator(
                holder->fespace, coefficient, holder->mesh->GetDimension()));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_coefficient_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->vector)
        BadArgument("NGSolve LinearForm did not produce a vector");
    plhs[0] = Uint64Output(RegisterLinearForm(std::move(holder)));
}

void NGSolveLinearFormCreateBoundaryFromCoefficient(
    int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.linear_form.create_boundary_from_coefficient', "
            "fespace_handle, coefficient_handle [, label])");
    const auto& space_holder = FESpace(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    const std::string label = nrhs == 4
        ? Text(prhs[3], "label")
        : "radia_matlab_boundary_coefficient_linear_form";
    if (label.empty())
        BadArgument("label must not be empty");

    auto holder = std::make_unique<NGSolveLinearFormHandle>();
    holder->mesh = space_holder.mesh;
    holder->fespace = space_holder.fespace;
    holder->space = space_holder.space;
    holder->source_name = "boundary_coefficient";
    holder->label = label;
    holder->coefficient = coefficient;
    holder->radia_dependencies = CoefficientDependencies(Handle(prhs[2]));
    {
        ngcore::RegionTaskManager task_manager(shared_cpu_threads());
        ngcore::Flags flags;
        if (space_holder.is_complex) {
            auto form = std::make_shared<ngcomp::T_LinearForm<Complex>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientLinearIntegrator(
                holder->fespace, coefficient, true));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_complex_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        } else {
            auto form = std::make_shared<ngcomp::T_LinearForm<double>>(
                holder->fespace, label.c_str(), flags);
            form->AddIntegrator(MakeNGSolveBoundaryCoefficientLinearIntegrator(
                holder->fespace, coefficient));
            ngstd::LocalHeap local_heap(NGSolveAssemblyHeapBytes(1 << 26),
                                        "radia_matlab_boundary_linear_form");
            form->Assemble(local_heap);
            holder->vector = form->GetVectorPtr();
            holder->form = std::move(form);
        }
    }
    if (!holder->vector)
        BadArgument("NGSolve boundary LinearForm did not produce a vector");
    plhs[0] = Uint64Output(RegisterLinearForm(std::move(holder)));
}

void NGSolveLinearFormInfo(int nlhs, mxArray* plhs[], int nrhs,
                           const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.linear_form.info', handle)");
    const auto& holder = LinearForm(Handle(prhs[1]));
    const char* fields[] = {"space", "source", "label", "size",
                            "is_complex", "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 6, fields);
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "source", TextOutput(holder.source_name.c_str()));
    mxSetField(plhs[0], 0, "label", TextOutput(holder.label.c_str()));
    mxSetField(plhs[0], 0, "size",
               mxCreateDoubleScalar(holder.vector->Size()));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.vector->IsComplex()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveLinearFormVector(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.linear_form.vector', handle)");
    const auto& linear_form = LinearForm(Handle(prhs[1]));
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = linear_form.vector;
    holder->parent_linear_form = linear_form.form;
    holder->is_view = true;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveGridFunctionInfo(int nlhs, mxArray* plhs[], int nrhs,
                             const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.grid_function.info', handle)");
    const auto& holder = GridFunction(Handle(prhs[1]));
    const auto vector = holder.gridfunction->GetVectorPtr(0);
    const char* fields[] = {"name", "space", "order", "nograds",
                            "dimension", "vertices", "elements",
                            "dof_count", "multidim", "is_complex",
                            "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 11, fields);
    mxSetField(plhs[0], 0, "name",
               TextOutput(holder.gridfunction->GetName().c_str()));
    mxSetField(plhs[0], 0, "space", TextOutput(holder.space.c_str()));
    mxSetField(plhs[0], 0, "order", mxCreateDoubleScalar(holder.order));
    mxSetField(plhs[0], 0, "nograds", mxCreateLogicalScalar(holder.nograds));
    mxSetField(plhs[0], 0, "dimension",
               mxCreateDoubleScalar(holder.mesh->GetDimension()));
    mxSetField(plhs[0], 0, "vertices",
               mxCreateDoubleScalar(holder.mesh->GetNV()));
    mxSetField(plhs[0], 0, "elements",
               mxCreateDoubleScalar(holder.mesh->GetNE()));
    mxSetField(plhs[0], 0, "dof_count",
               mxCreateDoubleScalar(static_cast<double>(vector->Size())));
    mxSetField(plhs[0], 0, "multidim",
               mxCreateDoubleScalar(std::max(1, holder.gridfunction->GetMultiDim())));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(vector->IsComplex()));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveGridFunctionSetVector(int nlhs, mxArray* plhs[], int nrhs,
                                  const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.grid_function.set_vector', handle, values)");
    auto& holder = GridFunction(Handle(prhs[1]));
    SetNGSolveGridFunctionVector(holder, prhs[2]);
}

void NGSolveGridFunctionInterpolate(int nlhs, mxArray* plhs[], int nrhs,
                                    const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.grid_function.interpolate', gridfunction, coefficient)");
    auto& holder = GridFunction(Handle(prhs[1]));
    const auto coefficient = Coefficient(Handle(prhs[2]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    ngstd::LocalHeap local_heap(1 << 20, "radia_matlab_gridfunction_interpolate");
    ngcomp::SetValues(coefficient, *holder.gridfunction, ngfem::VOL, nullptr,
                      local_heap);
}

void NGSolveGridFunctionAsCoefficient(int nlhs, mxArray* plhs[], int nrhs,
                                      const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.grid_function.as_coefficient', handle)");
    const auto& holder = GridFunction(Handle(prhs[1]));
    auto coefficient = std::make_shared<ngcomp::GridFunctionCoefficientFunction>(
        holder.gridfunction);
    plhs[0] = Uint64Output(RegisterCoefficient(std::move(coefficient)));
}

void NGSolveGridFunctionVectorHandle(int nlhs, mxArray* plhs[], int nrhs,
                                     const mxArray* prhs[]) {
    if ((nrhs < 2 || nrhs > 3) || nlhs != 1)
        BadArgument(
            "usage: h = radia_mex('ngsolve.grid_function.vector_handle', "
            "gridfunction [, component])");
    const auto& gridfunction = GridFunction(Handle(prhs[1]));
    const int multidim = std::max(1, gridfunction.gridfunction->GetMultiDim());
    const int component = nrhs == 3
        ? PositiveInteger(prhs[2], "component") - 1
        : 0;
    if (component >= multidim)
        BadArgument("component must be between 1 and the GridFunction multidim count");
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = gridfunction.gridfunction->GetVectorPtr(component);
    holder->parent_gridfunction = gridfunction.gridfunction;
    holder->component = component;
    holder->is_view = true;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveVectorInfo(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "info = radia_mex('ngsolve.vector.info', handle)");
    const auto& holder = Vector(Handle(prhs[1]));
    const char* fields[] = {"size", "is_complex", "is_view", "component",
                            "taskmanager_threads"};
    plhs[0] = mxCreateStructMatrix(1, 1, 5, fields);
    mxSetField(plhs[0], 0, "size",
               mxCreateDoubleScalar(static_cast<double>(holder.vector->Size())));
    mxSetField(plhs[0], 0, "is_complex",
               mxCreateLogicalScalar(holder.vector->IsComplex()));
    mxSetField(plhs[0], 0, "is_view",
               mxCreateLogicalScalar(holder.is_view));
    mxSetField(plhs[0], 0, "component",
               mxCreateDoubleScalar(holder.is_view
                   ? static_cast<double>(holder.component + 1)
                   : 0.0));
    mxSetField(plhs[0], 0, "taskmanager_threads",
               mxCreateDoubleScalar(ngcore::TaskManager::GetNumThreads()));
}

void NGSolveVectorCopy(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "h = radia_mex('ngsolve.vector.copy', handle)");
    const auto& source = Vector(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    auto copy = source.vector->CreateVector();
    std::shared_ptr<ngla::BaseVector> copied = std::move(copy);
    copied->Set(1.0, *source.vector);
    auto holder = std::make_unique<NGSolveVectorHandle>();
    holder->vector = std::move(copied);
    holder->is_view = false;
    plhs[0] = Uint64Output(RegisterVector(std::move(holder)));
}

void NGSolveVectorSetZero(int nlhs, mxArray* plhs[], int nrhs,
                          const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 0,
               "radia_mex('ngsolve.vector.set_zero', handle)");
    auto& holder = Vector(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    holder.vector->SetZero();
}

void NGSolveVectorScale(int nlhs, mxArray* plhs[], int nrhs,
                        const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.vector.scale', scalar, handle)");
    const Complex scalar = ComplexScalar(prhs[1], "scalar");
    auto& holder = Vector(Handle(prhs[2]));
    if (!holder.vector->IsComplex() && scalar.imag() != 0.0)
        BadArgument("a real NGSolve vector cannot be scaled by a complex scalar");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (holder.vector->IsComplex())
        holder.vector->Scale(scalar);
    else
        holder.vector->Scale(scalar.real());
}

void NGSolveVectorAxpy(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 4, nlhs, 0,
               "radia_mex('ngsolve.vector.axpy', alpha, y, x)");
    const Complex alpha = ComplexScalar(prhs[1], "alpha");
    auto& y = Vector(Handle(prhs[2]));
    const auto& x = Vector(Handle(prhs[3]));
    if (y.vector->Size() != x.vector->Size())
        BadArgument("NGSolve vector sizes must match for axpy");
    if (y.vector->IsComplex() != x.vector->IsComplex())
        BadArgument("NGSolve vector scalar types must match for axpy");
    if (!y.vector->IsComplex() && alpha.imag() != 0.0)
        BadArgument("a real NGSolve vector cannot use a complex axpy scalar");
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (y.vector->IsComplex())
        y.vector->Add(alpha, *x.vector);
    else
        y.vector->Add(alpha.real(), *x.vector);
}

void NGSolveVectorDot(int nlhs, mxArray* plhs[], int nrhs,
                      const mxArray* prhs[]) {
    if ((nrhs < 3 || nrhs > 4) || nlhs != 1)
        BadArgument(
            "usage: value = radia_mex('ngsolve.vector.dot', left, right "
            "[, conjugate])");
    const auto& left = Vector(Handle(prhs[1]));
    const auto& right = Vector(Handle(prhs[2]));
    if (left.vector->Size() != right.vector->Size())
        BadArgument("NGSolve vector sizes must match for dot");
    if (left.vector->IsComplex() != right.vector->IsComplex())
        BadArgument("NGSolve vector scalar types must match for dot");
    const bool conjugate = nrhs == 4 ? Boolean(prhs[3], "conjugate") : false;
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    if (left.vector->IsComplex())
        plhs[0] = ComplexScalarOutput(
            left.vector->InnerProductC(*right.vector, conjugate));
    else
        plhs[0] = mxCreateDoubleScalar(
            left.vector->InnerProductD(*right.vector));
}

void NGSolveVectorNorm(int nlhs, mxArray* plhs[], int nrhs,
                       const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "value = radia_mex('ngsolve.vector.norm', handle)");
    const auto& holder = Vector(Handle(prhs[1]));
    ngcore::RegionTaskManager task_manager(shared_cpu_threads());
    plhs[0] = mxCreateDoubleScalar(holder.vector->L2Norm());
}

void NGSolveVectorValues(int nlhs, mxArray* plhs[], int nrhs,
                         const mxArray* prhs[]) {
    CheckArity(nrhs, 2, nlhs, 1,
               "values = radia_mex('ngsolve.vector.values', handle)");
    const auto& holder = Vector(Handle(prhs[1]));
    const std::size_t size = holder.vector->Size();
    if (holder.vector->IsComplex()) {
        const auto data = holder.vector->FVComplex();
        std::vector<Complex> values(size);
        for (std::size_t i = 0; i < size; ++i)
            values[i] = data[i];
        plhs[0] = ComplexMatrixOutput(values, size, 1);
    } else {
        const auto data = holder.vector->FVDouble();
        std::vector<double> values(size);
        for (std::size_t i = 0; i < size; ++i)
            values[i] = data[i];
        plhs[0] = RealColumn(values);
    }
}

void NGSolveVectorSetValues(int nlhs, mxArray* plhs[], int nrhs,
                            const mxArray* prhs[]) {
    CheckArity(nrhs, 3, nlhs, 0,
               "radia_mex('ngsolve.vector.set_values', handle, values)");
    auto& holder = Vector(Handle(prhs[1]));
    std::size_t rows = 0;
    std::size_t cols = 0;
    const auto values = ComplexMatrix(prhs[2], rows, cols, "values");
    if (values.size() != holder.vector->Size())
        BadArgument("values must contain exactly the NGSolve vector size");
    if (!holder.vector->IsComplex()) {
        for (const auto& value : values)
            if (value.imag() != 0.0)
                BadArgument("complex values cannot be assigned to a real NGSolve vector");
        auto data = holder.vector->FVDouble();
        for (std::size_t i = 0; i < values.size(); ++i)
            data[i] = values[i].real();
    } else {
        auto data = holder.vector->FVComplex();
        for (std::size_t i = 0; i < values.size(); ++i)
            data[i] = values[i];
    }
}
