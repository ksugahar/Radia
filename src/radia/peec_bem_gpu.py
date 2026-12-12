"""Python front end for the device-built flat P1 weak PEEC/BEM solver."""
import math
import time


def _solve_weak_peec_gpu(args, cli):

    if (args.coil_solver != "peec" or args.coupling_mode != "weak" or
            args.coil_only or not args.vol or not args.coil_step):
        raise ValueError("GPU weak PEEC/BEM requires a coil STEP and a workpiece VOL")
    if (args.wp_bem_backend != "hacapk" or args.impedance_model not in ("sibc","esim") or
            args.h1_order != 1 or not args.peec_proximity or
            args.coil_msh_output):
        raise ValueError("Select flat P1 HACApK and PEEC proximity for GPU weak heat")

    if args.impedance_model == "esim" and (
            not args.esim_per_panel or not args.bh_file or args.panel_zs_file or
            args.esim_anderson_m != 0 or args.esim_panel_evaluator == "direct"):
        raise ValueError("GPU ESIM requires per-panel table evaluation, a B-H file and damped Picard")
    if args.impedance_model == "sibc" and args.esim_per_panel:
        raise ValueError("--esim-per-panel requires --impedance-model esim")

    if args.wp_loop_work_backend not in (None, "device-hacapk"):
        raise ValueError("GPU weak PEEC/BEM requires device-hacapk loop work")
    if not all(math.isfinite(value) and value > 0 for value in
               (args.frequency, args.sigma, args.coil_sigma, args.mu_r, args.wp_aca_eps)):
        raise ValueError("GPU weak PEEC/BEM requires positive finite frequency, material and ACA inputs")
    if not math.isfinite(args.current) or args.current == 0:
        raise ValueError("GPU weak PEEC/BEM requires a finite nonzero port current")
    if not 0 < args.wp_gmres_tol <= 1e-6:
        raise ValueError("--wp-gmres-tol must be positive and at most 1e-6 for GPU weak PEEC/BEM")
    if args.fin_prima_order is not None:
        raise ValueError("--fin-prima-order requires --coil-solver fin-volume")
    if args.esim_panel_evaluator is not None and not args.esim_per_panel:
        raise ValueError("--esim-panel-evaluator requires --esim-per-panel")

    import numpy as np
    from ngsolve import Mesh
    from radia.bem.sibc_hacapk import extract_surface_curved
    from radia.coil_from_cad import FilamentsFromStandardForTheExchangeOfProductModelData

    start = time.perf_counter()
    mesh = Mesh(args.vol)
    curve_order = cli._detect_vol_curving_order(args.vol)
    if curve_order != 1:
        raise ValueError("GPU PEEC/BEM requires a flat workpiece mesh")
    if args.wp_label in set(mesh.GetMaterials()):
        from surface_mesh_extract import _extract_surface_mesh_filtered
        body, mapping = _extract_surface_mesh_filtered(
            mesh, keep_label=args.wp_label, return_vertex_map=True)
    elif args.wp_label in set(mesh.GetBoundaries()):
        body, mapping = cli._extract_bnd_only_inline(mesh, args.wp_label), None
    else:
        raise ValueError(f"Unknown workpiece label {args.wp_label!r}")
    chi, genus = cli._wp_genus_check(body)
    cli._resolve_workpiece_backend(args,genus,body.nv)
    loop_mode, use_loop, skip = cli._resolve_weak_loop_mode(args, genus, args.h1_order)
    xyz, triangles, vertex_order, _ = extract_surface_curved(body, geom_order=1)
    loop_input = topology = None
    if use_loop:
        if len(triangles)>20000:
            raise ValueError("Weak genus-one GPU workpiece exceeds the 20000-face limit")
        from radia.bem_loop_extension import _carrier_spanning_tree, _prepare_loop_topology
        topology = _prepare_loop_topology(xyz,triangles,None,None)
        root,parents,_ = _carrier_spanning_tree(topology["tris_o"])
        tree = np.array([root if i==root else parents[i] for i in range(len(topology["pts_o"]))],
                        dtype=np.int32)
        loop_input = {
            "vertices":topology["pts_o"],"triangles":topology["tris_o"],"parent":tree,
            "ring":topology["ring"],
            "seam":np.asarray([(i,topology["dup"][i]) for i in topology["cut"]],dtype=np.int32),
        }
    mesh_elapsed = time.perf_counter()-start

    begin_coil = time.perf_counter()
    cad = FilamentsFromStandardForTheExchangeOfProductModelData(args.coil_step, sigma=args.coil_sigma,
        n_peri=args.peec_n_peri, use_coil_builder=True, geometry_only=True)
    raw = cad["segment_geometry"]
    branches = np.column_stack([raw["segment_centers"],raw["segment_directions"],
        raw["segment_lengths"],raw["segment_widths"],raw["segment_heights"],raw["segment_sigmas"]])
    mapping_filament = np.empty(len(branches), dtype=np.int32)
    for k, branch_indices in enumerate(cad["seg_of_filament"]):
        mapping_filament[branch_indices] = k
    paths = cad["filament_paths"]
    field_segments = np.asarray([(*p1,*p2) for path in paths for p1,p2 in path],dtype=float)
    field_windings = np.repeat(np.arange(len(paths),dtype=np.int32),[len(path) for path in paths])
    topology_elapsed = time.perf_counter()-begin_coil

    omega = 2*math.pi*args.frequency
    coil_material = cli._peec_cross_section_model(cad,args.coil_sigma,omega,args.peec_n_peri)
    if coil_material is None:
        raise ValueError("GPU PEEC proximity requires a cross-section impedance model")
    from em_material import EMMaterial, LoadFluxDensityFieldStrengthFile
    body_material = EMMaterial(name="wp",sigma=args.sigma,mu_r=args.mu_r,
                               bh_curve=LoadFluxDensityFieldStrengthFile(args.bh_file) if args.bh_file else None)
    delta = body_material.ComputeSkinDepth(args.frequency)
    z = (1.+1.j)/(args.sigma*delta)
    panel_z = np.empty(0,dtype=np.complex128)
    if args.panel_zs_file:
        from radia.surface_impedance import _read_panel_impedance
        panel_z = _read_panel_impedance(args.panel_zs_file,body,frequency_hz=args.frequency).values

    esim = evaluator = None
    if args.impedance_model == "esim":
        from radia.esim_cell_problem import require_esim_converged
        from radia.esim_panel_evaluator import PanelESIMEvaluator
        cell = body_material.CreateESIMSolver(
            args.frequency,args.half_thickness,geometry="cylinder",**cli._depth_controls(args))
        seed = complex(require_esim_converged(cell.solve(5.0),"GPU BEM ESIM seed cell solve")["Z"])
        panel_z = np.full(len(triangles),seed,dtype=np.complex128)
        evaluator = PanelESIMEvaluator(cell,mode="table",interpolation_tol=args.esim_tol/10,
                                     max_table_cells=args.esim_table_max_cells)
        esim = {"prepare_table":evaluator._interpolation_table,"max_iterations":args.esim_max_iter,
                "relaxation":args.esim_relax,"tolerance":args.esim_tol}
    from radia.gpu import _native
    _peec_bem_cuda = _native("_peec_bem_cuda")
    excitation = _peec_bem_cuda.Excitation()
    excitation.windings = len(paths)
    excitation.perimeter_filaments = args.peec_n_peri
    excitation.max_proximity_iterations = args.peec_proximity_max_iter
    excitation.port_current = args.current
    excitation.frequency = args.frequency
    excitation.conductivity = args.coil_sigma
    excitation.perimeter = coil_material["perimeter_m"]
    excitation.internal_impedance = coil_material["impedance_per_m"]
    excitation.dc_resistance = coil_material["dc_resistance_per_m"]
    excitation.proximity_tolerance = args.peec_proximity_tol
    excitation.relaxation = args.peec_proximity_relax
    excitation.workpiece_aca_tolerance = args.wp_aca_eps
    excitation.workpiece_linear_tolerance = args.wp_gmres_tol
    result = _peec_bem_cuda.solve_weak(
        xyz, triangles, field_segments, field_windings, branches,
        raw["segment_cross_section"], raw["segment_parent"], mapping_filament,
        excitation, z, panel_z, loop_input, esim)

    field = np.empty(body.nv)
    heat = np.empty(body.nv)
    field[vertex_order] = result.pop("surface_field_amplitude_A_per_m")
    heat[vertex_order] = result.pop("surface_heat_W_per_m2")
    loss = float(result["workpiece_loss_W"])
    certification_error = None
    if evaluator is not None:
        panel_z = np.asarray(result["held_panel_impedance"],dtype=np.complex128)
        direct = evaluator.certify(result["panel_field_amplitude"])
        certification_error = float(np.max(np.abs(direct-panel_z)/np.maximum(np.abs(panel_z),1e-30)))
        if not np.isfinite(certification_error) or certification_error>args.esim_tol:
            raise RuntimeError("GPU BEM final ESIM constitutive mismatch exceeds tolerance")
    from radia.workpiece_surface import _check_sibc_reaction_power
    power_error = _check_sibc_reaction_power(loss,result["conjugate_reaction_power_W"])
    qsurf, vol, hfield = cli._save_weak_heat_fields(
        args, mesh, body, mapping, heat, field, loss, panel_impedance=bool(panel_z.size))
    mesh_output = ""
    if args.msh_output:
        from radia.gmsh_post_export import GmshPostExport
        post = GmshPostExport(body,boundary=True)
        post.add_scalar_field("q_surf_W_per_m2",heat)
        post.write(args.msh_output)
        mesh_output = str(args.msh_output)
    areas = .5*np.linalg.norm(np.cross(xyz[triangles[:,1]]-xyz[triangles[:,0]],
                                      xyz[triangles[:,2]]-xyz[triangles[:,0]]),axis=1)
    weights = np.bincount(triangles.ravel(),weights=np.repeat(areas/3.,3),minlength=len(xyz))
    area = float(np.sum(areas))
    ht_rms = float(np.sqrt(weights @ (field[vertex_order]**2)/area))
    z_report = complex(np.average(panel_z,weights=areas)) if panel_z.size else z
    volt = result["coil_voltage_V"]/args.current
    timing = result["timings"]
    coil = {
        "L_coil":volt.imag/omega,"R_coil":volt.real,"n_filaments":len(paths),
        "t_coil_topology_s":topology_elapsed,"t_coil_solve_s":timing["coil_solve_s"],
    }
    wp = {
        "P_wp":loss,"A_wp":area,"H_t_rms":ht_rms,"wp_reaction_power_W":result["conjugate_reaction_power_W"],
        "wp_power_balance_relative_error":power_error,"wp_power_balance_tolerance":0.1,
        "qsurf_method":"solved-total-field-lumped-P1","qsurf_sol":qsurf,"qsurf_em_vol":vol,"ht_sol":hfield,
        "delta_L_nH":result["delta_L_nH"],"delta_R_mOhm":result["delta_R_mOhm"],
        "delta_R_power_mOhm":result["delta_R_power_mOhm"],"wp_dissipation_R_mOhm":result["delta_R_power_mOhm"],
        "delta_R_power_relative_difference":result["delta_R_power_relative_difference"],
        "wp_mesh_nv":body.nv,"wp_mesh_n_tris":len(triangles),"wp_ndof":body.nv,"wp_euler_chi":chi,"wp_genus":genus,
        "wp_loop_dof_mode":loop_mode,"wp_loop_dof_skip_reason":skip,
        "wp_gmres_info":0,"wp_linear_residual_rel":result["bem_true_residual"],"wp_linear_residual_limit":1e-6,
        "Z_s_wp_real":z_report.real,"Z_s_wp_imag":z_report.imag,"skin_depth_wp_mm":1000.*delta,
        "impedance_model":args.impedance_model,"esim_iterations":0,"esim_converged":None,
        "esim_fixed_point_relative_error":None,"esim_history":[],
        "msh_file":mesh_output,"t_wp_mesh_s":mesh_elapsed,"t_bem_assembly_s":timing["workpiece_assembly_s"],
        "t_phi_inc_s":None,"wp_phi_inc":"surface-poisson","wp_phi_inc_grad_residual":result["incident_projection_relative_error"],
        "t_bem_solve_s":timing["body_solve_and_post_s"],
    }
    if evaluator is not None:
        wp.update({
            "esim_iterations":len(result["esim_iteration_mismatch"]),"esim_converged":True,
            "esim_fixed_point_relative_error":certification_error,
            "esim_history":[{"iteration":i+1,"constitutive_relative_error":error}
                            for i,error in enumerate(result["esim_iteration_mismatch"])],
            "esim_panel_evaluation":evaluator.diagnostics(),"esim_per_panel":True,
            "esim_impedance_layout":"BND-element-order","Z_s_mean_weighting":"surface-area",
            "esim_per_panel_centroids":xyz[triangles].mean(axis=1).tolist(),
            "esim_per_panel_Z_s_real":panel_z.real.tolist(),"esim_per_panel_Z_s_imag":panel_z.imag.tolist(),
            "esim_per_panel_H_t":result["panel_field_amplitude"],
        })
    if topology is not None:
        loop=result["loop"]
        alpha=loop["current_A"]
        phase=math.degrees(math.atan2(alpha.imag,alpha.real))
        frozen=loop["frozen_power_W"]
        wp.update({
            "wp_loop_dof":True,"wp_loop_dof_mode":args.wp_loop_dof,
            "wp_loop_automatic_carrier":topology["automatic_carrier"],
            "wp_loop_section_anchor_m":[topology["rho0"],topology["z0"]],
            "wp_loop_impedance_assembly":"weighted-panel" if panel_z.size else "scalar",
            "wp_loop_work_diagnostics":{"magnetic_work_symmetry":loop["reciprocal_work_error"],
                                        "theta_jump_sigma":loop["theta_jump_std"]},
            "wp_loop_body_backend":"device-hacapk","wp_loop_linear_solver":"complex-gmres",
            "wp_loop_linear_residual_rel":result["bem_true_residual"],
            "wp_loop_faraday_residual_rel":loop["faraday_relative_error"],
            "wp_loop_alpha_A":abs(alpha),"wp_loop_alpha_deg":phase,
            "wp_loop_theta_jump":loop["theta_jump"],"wp_loop_cut_n_vertices":topology["n_cut"],
            "wp_loop_P_frozen_W":frozen,
            "wp_loop_H_t_frozen_A_per_m":math.sqrt(loop["frozen_field_square_area"]/area),
            "wp_loop_screening_ratio":loss/max(frozen,1e-30),
            "wp_loop_regime":cli._loop_regime(phase),"t_loop_dof_s":loop["loop_elapsed_s"],
        })
    output = cli._assemble_full_output(args,coil,wp)
    output.update({"Backend":"gpu","wp_bem_backend":"hacapk","device_timing":timing,
                   "transfer_ledger":result["transfer_ledger"],"coil_true_residual":result["coil_true_residual"],
                   "total_elapsed_s":time.perf_counter()-start})
    return output
