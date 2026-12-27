class TaskExecutor final : public radia::hddm::Executor {
public:
    size_t workers() const noexcept override { return ngcore::TaskManager::GetNumThreads(); }
    void for_each(size_t count, const Task& task) const override
    {
        ngcore::ParallelFor(count, [&](size_t i) {
            task(i, ngcore::TaskManager::GetThreadId());
        });
    }
};

template<class T>
radia::hddm::View<T> ViewOf(const std::vector<T>& data)
{
    return {data.data(), data.size()};
}

class HDDM {
    using Result = radia::hddm::Result;
    radia::hddm::Options options;
    std::vector<int> dofs, vertices;
    std::vector<size_t> dof_offsets{0}, vertex_offsets{0};
    std::vector<Complex> matrices;
    std::vector<std::array<int, 2>> endpoints;
    std::vector<std::array<double, 3>> points;
    std::vector<unsigned char> free;
    std::vector<unsigned char> check_vertex;
    TaskExecutor executor;
    radia::hddm::SerialCommunicator communicator;
    std::unique_ptr<radia::hddm::PreparedSolver> prepared;
    Result result;
    std::shared_ptr<const NGS_Object> original_form;
    size_t assembly_stamp = 0;
    static constexpr double SourceDivergenceLimit = 1e-3;
    static constexpr double NotMeasured = std::numeric_limits<double>::quiet_NaN();
    double source_divergence = NotMeasured;
    size_t checked_vertices = 0;
    using Clock = std::chrono::steady_clock;
    double matrix_seconds = 0;
    std::map<std::string, int> element_types;
    int order = 0;
    bool has_latest_result = false;
    size_t threads = 1;
    std::string status = "prepared", reason;

    static auto JsonNumber(double value) {
        return std::isfinite(value) ? nanobind::object(nanobind::float_(value))
                                    : nanobind::object(nanobind::none());
    }

public:
    static constexpr const char* Version = "6.0.0-experimental.1";

    HDDM(const BilinearForm& form, double tolerance, int edges) try
    {
        const auto start = Clock::now();
        threads = executor.workers();
        if (!std::isfinite(tolerance) || tolerance <= 0 || edges < 1)
            throw std::invalid_argument("Use a positive finite Tolerance and positive EdgesPerSubdomain");
        options.tolerance = tolerance;
        options.edges_per_subdomain = edges;
        auto space = form.GetFESpace();
        auto mesh = space->GetMeshAccess();
        const auto* hcurl = dynamic_cast<const HCurlHighOrderFESpace*>(space.get());
        if (!hcurl || !space->IsComplex())
            throw std::invalid_argument("Expected complex HCurl, got " + space->GetClassName());
        if (space->GetOrder() > 3)
            throw std::invalid_argument("Expected HCurl order <= 3, got " + std::to_string(space->GetOrder()));
        order = space->GetOrder();
        auto flags = space->GetFreeDofs();
        free.resize(space->GetNDof());
        for (size_t d = 0; d < free.size(); ++d)
            free[d] = !flags || flags->Test(d);
        if (std::none_of(free.begin(), free.end(), [](auto flag) { return flag; }))
            throw std::invalid_argument("Expected at least one free DOF, got 0");

        endpoints.resize(free.size(), {-1, -1});
        Array<DofId> numbers;
        for (size_t edge = 0; edge < mesh->GetNEdges(); ++edge) {
            hcurl->GetEdgeDofNrs(int(edge), numbers);
            if (numbers.Size() == 0 || numbers[0] < 0 || size_t(numbers[0]) >= free.size())
                throw std::invalid_argument("Expected one regular DOF per mesh edge");
            const auto ends = mesh->GetEdgePNums(edge);
            for (size_t j = 1; j < numbers.Size(); ++j) {
                const auto d = numbers[j];
                if (d < 0 || size_t(d) >= free.size())
                    throw std::invalid_argument("Expected a regular edge DOF");
                endpoints[d] = {ends[0], ends[0]};
            }
            endpoints[numbers[0]] = {std::min(ends[0], ends[1]), std::max(ends[0], ends[1])};
        }
        for (size_t vertex = 0; vertex < mesh->GetNP(); ++vertex) {
            const auto p = mesh->GetPoint<3>(vertex);
            points.push_back({p[0], p[1], p[2]});
        }
        for (const auto& element : mesh->Elements(VOL)) {
            ++element_types[ngfem::ElementTopology::GetElementName(mesh->GetElType(element))];
            space->GetDofNrs(element, numbers);
            for (const int d : numbers) {
                if (d < 0 || size_t(d) >= free.size())
                    throw std::invalid_argument("Expected regular uncompressed element DOFs");
                dofs.push_back(d);
                if (endpoints[d][0] < 0) {
                    const int vertex = mesh->GetElVertices(element)[0];
                    endpoints[d] = {vertex, vertex};
                }
            }
            for (int vertex : mesh->GetElVertices(element))
                vertices.push_back(vertex);
            dof_offsets.push_back(dofs.size());
            vertex_offsets.push_back(vertices.size());
        }
        for (size_t d = 0; d < endpoints.size(); ++d) {
            if (endpoints[d][0] < 0) {
                if (free[d]) throw std::invalid_argument("Expected every free DOF to belong to a volume element");
                endpoints[d] = {0, 0};
            }
        }
        const bool no_gradients = std::get<1>(space->GetCArgs()).GetDefineFlag("nograds");
        matrices = ElementMatrices(form, 0, int(mesh->GetNE()));
        check_vertex.assign(points.size(), 1);
        std::vector<unsigned char> seen(points.size(), 0);
        size_t offset = 0;
        for (size_t e = 0; e + 1 < dof_offsets.size(); ++e) {
            const size_t width = dof_offsets[e + 1] - dof_offsets[e];
            double scale = 0, imaginary_scale = 0;
            for (size_t k = 0; k < width * width; ++k) {
                const auto a = matrices[offset + k];
                if (!std::isfinite(a.real()) || !std::isfinite(a.imag()))
                    throw std::invalid_argument("Expected finite element matrix at element " + std::to_string(e));
                scale = std::max(scale, std::abs(a));
            }
            for (size_t i = 0; i < width; ++i) {
                for (size_t j = 0; j < width; ++j) {
                    const auto a = matrices[offset + i * width + j];
                    const auto b = matrices[offset + j * width + i];
                    if (std::abs(a - b) > 1e-10 * scale)
                        throw std::invalid_argument("Expected a symmetric matrix at element " + std::to_string(e));
                    imaginary_scale = std::max(imaginary_scale, std::abs(a.imag()));
                }
            }
            // A conductor acts on gradients: Im(M grad p_v) != 0 for some vertex v. The curl
            // term does not, so a complex reluctivity in air is not taken for a conductor.
            const auto element_dofs = [&](size_t j) { return endpoints[dofs[dof_offsets[e] + j]]; };
            bool conducting = false;
            size_t edge_dofs = 0;
            for (size_t j = 0; j < width; ++j)
                edge_dofs += element_dofs(j)[0] != element_dofs(j)[1];
            for (size_t k = vertex_offsets[e]; imaginary_scale > 0 && !conducting && k < vertex_offsets[e + 1]; ++k) {
                for (size_t i = 0; i < width && !conducting; ++i) {
                    double action = 0;
                    for (size_t j = 0; j < width; ++j) {
                        const auto [a, b] = element_dofs(j);
                        if (a == b) continue;
                        if (b == vertices[k]) action += matrices[offset + i * width + j].imag();
                        if (a == vertices[k]) action -= matrices[offset + i * width + j].imag();
                    }
                    conducting = std::abs(action) > 1e-10 * imaginary_scale;
                }
            }
            const auto& gradients = hcurl->GetGradientDomains();
            for (size_t k = vertex_offsets[e]; k < vertex_offsets[e + 1]; ++k) {
                seen[vertices[k]] = 1;
                if (conducting) check_vertex[vertices[k]] = 0;
            }
            // Lowest-order edge functions only: no higher-order gradient can be present.
            if (width > edge_dofs && !no_gradients && !conducting && (gradients.Size() == 0 ||
                gradients.Test(mesh->GetElIndex(ElementId(VOL, int(e))))))
                throw std::invalid_argument("Expected gradientdomains to disable higher-order gradients in nonconducting element " + std::to_string(e) +
                    " (give one 0 or 1 per material, 0 where the conductivity is zero)");
            offset += width * width;
        }
        for (size_t v = 0; v < points.size(); ++v)
            check_vertex[v] &= seen[v];
        for (size_t d = 0; d < endpoints.size(); ++d) {
            const auto [a, b] = endpoints[d];
            if (a != b && !free[d]) check_vertex[a] = check_vertex[b] = 0;
        }
        checked_vertices = std::count(check_vertex.begin(), check_vertex.end(), 1);
        original_form = form.shared_from_this();
        assembly_stamp = form.GetTimeStamp();
        matrix_seconds = std::chrono::duration<double>(Clock::now() - start).count();
    } catch (const std::exception& error) {
        throw std::invalid_argument(std::string(error.what()) +
            ". Use a complex HCurl volume form of order 0 to 3 with unconstrained DOFs, "
            "standard element DOF numbering, finite symmetric matrices and no static condensation. "
            "For order 1 and above disable gradientdomains in air.");
    }

    std::shared_ptr<BaseVector> Solve(const BaseVector& rhs) try
    {
        threads = executor.workers();
        status = "refused";
        reason.clear();
        has_latest_result = false;
        result = {};
        source_divergence = NotMeasured;
        const auto* form = dynamic_cast<const BilinearForm*>(original_form.get());
        if (form && form->GetTimeStamp() != assembly_stamp)
            throw std::invalid_argument("Form was assembled again. Construct HDDM again from the assembled form.");
        if (form) {
            // Factors, partition and residual checks all depend on the constrained unknowns.
            const auto space = form->GetFESpace();
            const auto flags = space->GetFreeDofs();
            bool same = space->GetNDof() == free.size();
            for (size_t d = 0; same && d < free.size(); ++d)
                same = bool(free[d]) == (!flags || flags->Test(d));
            if (!same)
                throw std::invalid_argument("The unknowns or FreeDofs of the space changed. Construct HDDM again.");
        }
        if (!rhs.IsComplex())
            throw std::invalid_argument("Expected a complex RHS, got a real one");
        if (rhs.EntrySize() != 2)
            throw std::invalid_argument("Expected a scalar RHS, got several components per entry");
        if (rhs.Size() != free.size())
            throw std::invalid_argument("Expected a scalar complex RHS of length " + std::to_string(free.size()) +
                                        ", got length " + std::to_string(rhs.Size()));
        auto entries = rhs.FV<Complex>();
        std::vector<Complex> values(free.size());
        for (size_t d = 0; d < values.size(); ++d) {
            if (!std::isfinite(entries(d).real()) || !std::isfinite(entries(d).imag()))
                throw std::invalid_argument("Expected finite RHS entries");
            if (free[d]) values[d] = entries(d);
        }
        std::vector<Complex> divergence(points.size());
        std::vector<double> divergence_scale(points.size());
        for (size_t d = 0; d < endpoints.size(); ++d) {
            const auto [a, b] = endpoints[d];
            if (a == b || !free[d]) continue;
            divergence[a] -= values[d];
            divergence[b] += values[d];
            divergence_scale[a] += std::abs(values[d]);
            divergence_scale[b] += std::abs(values[d]);
        }
        const double scale_floor = std::numeric_limits<double>::epsilon() *
            *std::max_element(divergence_scale.begin(), divergence_scale.end());
        double peak = 0;
        size_t peak_vertex = 0;
        for (size_t v = 0; v < points.size(); ++v) {
            if (!check_vertex[v] || divergence_scale[v] <= scale_floor) continue;
            const double ratio = std::abs(divergence[v]) / divergence_scale[v];
            if (ratio > peak) {
                peak = ratio;
                peak_vertex = v;
            }
        }
        if (checked_vertices) source_divergence = peak;
        if (peak > SourceDivergenceLimit) {
            std::ostringstream message;
            message.precision(17);
            message << "RHS has a gradient component at nonconducting vertex " << peak_vertex
                    << "; source divergence ratio " << peak << " exceeds limit "
                    << SourceDivergenceLimit
                    << ". Correct the coil current with radia.meshed_current.CorrectCoilCurrent, "
                       "make the mesh follow the coil, or raise the integration order of the source.";
            throw std::invalid_argument(message.str());
        }
        radia::hddm::ElementProblem problem{
            ViewOf(dofs), ViewOf(vertices), ViewOf(dof_offsets), ViewOf(vertex_offsets),
            ViewOf(matrices), ViewOf(endpoints), ViewOf(points), ViewOf(free),
            {}
        };
        status = "not_converged";
        try {
            if (!prepared)
                prepared = std::make_unique<radia::hddm::PreparedSolver>(problem, options, executor, communicator);
            result = prepared->Solve(ViewOf(values));
        } catch (const std::exception& error) {
            const std::string message = std::string(error.what()) + " [EdgesPerSubdomain=" +
                std::to_string(options.edges_per_subdomain) + "]";
            if (message.find("pivot") != std::string::npos)
                throw std::runtime_error(message +
                    ". Possible causes include extremely thin elements, insufficient mass term in air, "
                    "or inadequate boundary conditions.");
            if (message.find("relaxed gauge face is materially indefinite") != std::string::npos)
                throw std::runtime_error(message + (options.edges_per_subdomain > 1000
                    ? ". Use a smaller EdgesPerSubdomain (default 1000)."
                    : ". Check the mesh for extremely thin elements."));
            throw std::runtime_error(message);
        }
        has_latest_result = true;
        if (result.stop_reason != radia::hddm::StopReason::converged) {
            std::ostringstream message;
            message << std::scientific << std::setprecision(3)
                    << "HDDM did not converge after " << result.iterations
                    << " iterations. True residual: " << result.true_residual
                    << ", tolerance: " << options.tolerance
                    << ", EdgesPerSubdomain: " << options.edges_per_subdomain;
            throw std::runtime_error(message.str());
        }
        std::shared_ptr<BaseVector> output = rhs.CreateVector();
        auto data = output->FV<Complex>();
        for (size_t d = 0; d < values.size(); ++d)
            data(d) = result.solution[d];
        if (form && form->GetNLevels()) {
            auto product = rhs.CreateVector();
            const auto& matrix = form->GetMatrix();
            const auto* graph = dynamic_cast<const MatrixGraph*>(&matrix);
            const auto multiply = [&] { matrix.Mult(*output, *product); };
            // NGSolve fixes the row balancing at assembly and its parallel multiply
            // throws for some other thread counts. A fresh thread has no
            // TaskManager and multiplies serially.
            const auto parts = graph ? graph->GetBalancing().Size() : 0;
            if (ngcore::GetTaskManager() && parts && parts != threads)
                std::async(std::launch::async, multiply).get();
            else
                multiply();
            const auto assembled = (*product).FV<Complex>();
            double residual_norm = 0, rhs_norm = 0;
            for (size_t d = 0; d < values.size(); ++d) {
                if (!free[d]) continue;
                residual_norm = std::hypot(residual_norm, std::abs(values[d] - assembled(d)));
                rhs_norm = std::hypot(rhs_norm, std::abs(values[d]));
            }
            const double assembled_residual = rhs_norm > 0 ? residual_norm / rhs_norm
                : residual_norm == 0 ? 0 : std::numeric_limits<double>::infinity();
            result.true_residual = std::isfinite(assembled_residual)
                ? std::max(result.true_residual, assembled_residual)
                : std::numeric_limits<double>::infinity();
            if (!(residual_norm <= options.tolerance * rhs_norm)) {
                std::ostringstream message;
                message << std::scientific << std::setprecision(3)
                        << "Solution failed the residual check against assembled Form.mat. "
                        << "Relative residual: " << result.true_residual
                        << ", tolerance: " << options.tolerance
                        << ". Assemble Form after changing its coefficients and construct HDDM again.";
                throw std::runtime_error(message.str());
            }
        }
        status = "converged";
        return output;
    } catch (const std::exception& error) {
        reason = error.what();
        throw;
    }

public:
    nanobind::dict Report() const {
        namespace nb = nanobind;
        nb::dict report, seconds, types;
        report["status"] = status.c_str();
        report["reason"] = reason.c_str();
        report["true_residual"] = has_latest_result ? JsonNumber(result.true_residual) : nb::object(nb::none());
        report["tolerance"] = options.tolerance;
        report["iterations"] = has_latest_result ? result.iterations : 0;
        seconds["matrix"] = matrix_seconds;
        seconds["partition"] = result.partition_seconds;
        seconds["setup"] = result.setup_seconds;
        seconds["solve"] = has_latest_result ? result.solve_seconds : 0;
        report["seconds"] = seconds;
#ifdef _WIN32
        PROCESS_MEMORY_COUNTERS memory{};
        if (GetProcessMemoryInfo(GetCurrentProcess(), &memory, sizeof(memory)))
            report["peak_process_memory_bytes"] = memory.PeakWorkingSetSize;
        else
#endif
            report["peak_process_memory_bytes"] = nb::none();
        report["factor_memory_bytes"] = result.factor_bytes;
        report["elements"] = dof_offsets.size() - 1;
        for (const auto& [type, count] : element_types) types[type.c_str()] = count;
        report["element_types"] = types;
        report["order"] = order;
        report["unknowns"] = free.size();
        report["free_unknowns"] = std::count(free.begin(), free.end(), 1);
        report["subdomains_per_level"] = nb::cast(result.subdomains_per_level);
        report["partition_label_hash"] = result.partition_label_hash;
        report["partition_coarse_pieces"] = result.partition_coarse_pieces;
        report["threads"] = threads;
        report["source_divergence"] = JsonNumber(source_divergence);
        report["source_checked_vertices"] = checked_vertices;
        report["source_divergence_limit"] = SourceDivergenceLimit;
        report["module_version"] = Version;
        report["ngsolve_version"] = nb::module_::import_("ngsolve").attr("__version__");
        return report;
    }

    nanobind::object SourceDivergence() const { return JsonNumber(source_divergence); }
    int Iterations() const { return result.iterations; }
    nanobind::object TrueResidual() const {
        return has_latest_result ? JsonNumber(result.true_residual) : nanobind::object(nanobind::none());
    }
};
