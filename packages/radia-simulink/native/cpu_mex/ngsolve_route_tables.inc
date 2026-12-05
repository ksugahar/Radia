using Entry = void (*)(int, mxArray**, int, const mxArray**);
struct Route { const char* command; Entry entry; };
constexpr Route beam_routes[] = {
    {"beam.step", radia::matlab::beam::BeamStep},
    {"beam.track", radia::matlab::beam::BeamTrack},
    {"beam.transfer.propagate_variational", radia::matlab::beam::Propagate},
    {"beam.hamiltonian.canonical_body_jet", radia::matlab::beam::CanonicalHamiltonianJet},
    {"beam.lie.map_tensors_spoly", radia::matlab::beam::LieMapTensorsSpoly},
    {"beam.lie.dragt_finn_factorize", radia::matlab::beam::LieDragtFinnFactorize},
    {"beam.lie.apply_dragt_finn_batch", radia::matlab::beam::LieApplyDragtFinnBatch},
    {"beam.orbit.track_reference_3d", BeamOrbit3D},
    {"beam.orbit.track_reference_to_plane", BeamOrbitToPlane},
};

constexpr Route bem_routes[] = {
    {"bem.assemble_sldl", BemGalerkin<false>},
    {"bem.assemble_sldl_p2", BemGalerkin<true>},
};

constexpr Route biot_savart_routes[] = {
    {"biot_savart.a_segments_complex", BiotSavartSegments},
    {"biot_savart.a_triangles_complex", BiotSavartTriangles<true>},
    {"biot_savart.b_triangles_complex", BiotSavartTriangles<false>},
};

constexpr Route energy_stop_routes[] = {
    {"energy_stop.create", EnergyCreate},
    {"energy_stop.destroy", EnergyDestroy},
    {"energy_stop.info", EnergyInfo},
    {"energy_stop.state0", EnergyState0},
    {"energy_stop.forward", +[](int nl, mxArray** out, int nr, const mxArray** in) { EnergyBatch(EnergyOperation::Forward, nl, out, nr, in); }},
    {"energy_stop.commit", +[](int nl, mxArray** out, int nr, const mxArray** in) { EnergyBatch(EnergyOperation::Commit, nl, out, nr, in); }},
    {"energy_stop.stored_energy", +[](int nl, mxArray** out, int nr, const mxArray** in) { EnergyBatch(EnergyOperation::StoredEnergy, nl, out, nr, in); }},
};

constexpr Route equivalence_routes[] = {
    {"equivalence.static_h", +[](int nl, mxArray** out, int nr, const mxArray** in) { RadiaEquivalenceSource("equivalence.static_h", nl, out, nr, in); }},
    {"equivalence.harmonic", +[](int nl, mxArray** out, int nr, const mxArray** in) { RadiaEquivalenceSource("equivalence.harmonic", nl, out, nr, in); }},
};

constexpr Route evrs_routes[] = {
    {"evrs.tmethod", EVRSTMethodAlgebra},
};

constexpr Route hacapk_routes[] = {
    {"hacapk.charge_gram.create_field_evaluator", ChargeGramCreateFieldEvaluator},
    {"hacapk.charge_gram.create_planar_field_evaluator", ChargeGramCreatePlanarFieldEvaluator},
    {"hacapk.charge_gram.directional_derivative_operator", ChargeGramDirectionalDerivativeOperatorCreate},
    {"hacapk.charge_gram_derivative.destroy", ChargeGramDerivativeDestroy},
    {"hacapk.charge_gram_derivative.entry", ChargeGramDerivativeEntry},
    {"hacapk.charge_gram_derivative.info", ChargeGramDerivativeInfo},
    {"hacapk.charge_gram_derivative.matvec_sym", ChargeGramDerivativeMatVecSym},
    {"hacapk.charge_gram.configured_field_functional_rows", ChargeGramConfiguredFieldFunctionalRows},
    {"hacapk.charge_gram.configured_field_functional_rows_directional_derivative", ChargeGramConfiguredFieldFunctionalRowsDirectionalDerivative},
    {"hacapk.charge_gram.configured_field_values_shape_derivative", ChargeGramConfiguredFieldValuesShapeDerivative},
    {"hacapk.charge_gram.create_analytic_polytope", ChargeGramCreateAnalyticPolytope},
    {"hacapk.charge_gram.create_analytic_tet", ChargeGramCreateAnalyticTet},
    {"hacapk.charge_gram.create_curved_high_order_tet", ChargeGramCreateCurvedHighOrderTet},
    {"hacapk.charge_gram.create_curved_polytope", ChargeGramCreateCurvedPolytope},
    {"hacapk.charge_gram.create_hex", ChargeGramCreateHex},
    {"hacapk.charge_gram.create_high_order_tet", ChargeGramCreateHighOrderTet},
    {"hacapk.charge_gram.create_local_polynomials", ChargeGramCreateLocalPolynomials},
    {"hacapk.charge_gram.create_planar_2d", ChargeGramCreatePlanar2D},
    {"hacapk.charge_gram.create_wedge", ChargeGramCreateWedge},
    {"hacapk.charge_gram.directional_derivative_contractions", ChargeGramDirectionalDerivativeContractions},
    {"hacapk.charge_gram.directional_derivative_contractions_many", ChargeGramDirectionalDerivativeContractionsMany},
    {"hacapk.charge_gram.hex_directional_derivative", ChargeGramHexDirectionalDerivative},
    {"hacapk.charge_gram.hex_face_self_block_directional_derivative", ChargeGramHexFaceSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.hex_volume_self_block_directional_derivative", ChargeGramHexVolumeSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.tet_charge_map_row_directional_rates", ChargeGramTetChargeMapRowDirectionalRates},
    {"hacapk.charge_gram.tet_directional_derivative", ChargeGramTetDirectionalDerivative},
    {"hacapk.charge_gram.tet_face_self_block_directional_derivative", ChargeGramTetFaceSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.tet_volume_self_block_directional_derivative", ChargeGramTetVolumeSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.wedge_directional_derivative", ChargeGramWedgeDirectionalDerivative},
    {"hacapk.charge_gram.wedge_face_self_block_directional_derivative", ChargeGramWedgeFaceSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.wedge_volume_self_block_directional_derivative", ChargeGramWedgeVolumeSelfBlockDirectionalDerivative},
    {"hacapk.charge_gram.apply_configured_linear_material_operator", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramLinearMaterialApply("hacapk.charge_gram.apply_configured_linear_material_operator", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.apply_configured_linear_material_operator_many", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramLinearMaterialApply("hacapk.charge_gram.apply_configured_linear_material_operator_many", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_charge_map", ChargeGramConfigureChargeMap},
    {"hacapk.charge_gram.configure_geometry_mass_matrix", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMass("hacapk.charge_gram.configure_geometry_mass_matrix", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_geometry_mass_matrix_ngsolve", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMassNGSolve("hacapk.charge_gram.configure_geometry_mass_matrix_ngsolve", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_mass_matrix", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMass("hacapk.charge_gram.configure_mass_matrix", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_mass_matrix_ngsolve", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfigureMassNGSolve("hacapk.charge_gram.configure_mass_matrix_ngsolve", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.configure_vector_charge_map", ChargeGramConfigureVectorChargeMap},
    {"hacapk.charge_gram.configured_active_hmatrix_stats", ChargeGramConfiguredActiveHMatrixStats},
    {"hacapk.charge_gram.configured_linear_material_candidate_clusters", ChargeGramConfiguredLinearMaterialCandidateClusters},
    {"hacapk.charge_gram.configured_linear_material_element_blocks", ChargeGramConfiguredLinearMaterialElementBlocks},
    {"hacapk.charge_gram.demag_apply", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfiguredApply("hacapk.charge_gram.demag_apply", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.demag_matrix", ChargeGramDemagMatrix},
    {"hacapk.charge_gram.geometry_mass_apply", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfiguredApply("hacapk.charge_gram.geometry_mass_apply", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.hex_state_breakdown", ChargeGramHexStateBreakdown},
    {"hacapk.charge_gram.hex_state_check", ChargeGramHexStateCheck},
    {"hacapk.charge_gram.hex_stored_nodes", ChargeGramHexStoredNodes},
    {"hacapk.charge_gram.mass_riesz", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramConfiguredApply("hacapk.charge_gram.mass_riesz", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.operator_info", ChargeGramOperatorInfo},
    {"hacapk.charge_gram.reduce_configured_candidate_directional_schur", ChargeGramReduceConfiguredCandidateDirectionalSchur},
    {"hacapk.charge_gram.reduce_configured_candidate_schur", ChargeGramReduceConfiguredCandidateSchur},
    {"hacapk.charge_gram.restore_geometry_mass_matrix", ChargeGramRestoreGeometryMassMatrix},
    {"hacapk.charge_gram.set_configured_constraints", ChargeGramSetConfiguredConstraints},
    {"hacapk.charge_gram.solve_configured_linear_material", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramSolveConfigured("hacapk.charge_gram.solve_configured_linear_material", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.solve_configured_linear_material_auto_prec", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramSolveConfigured("hacapk.charge_gram.solve_configured_linear_material_auto_prec", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.solve_configured_linear_material_auto_prec_many", ChargeGramSolveConfiguredMany},
    {"hacapk.charge_gram.set_image_rotations", ChargeGramSetImageRotations},
    {"hacapk.charge_gram.stats", ChargeGramStats},
    {"hacapk.charge_gram.create_sampled_laplace", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramCreateSampled("hacapk.charge_gram.create_sampled_laplace", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.create_sampled_planar_log", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        ChargeGramCreateSampled("hacapk.charge_gram.create_sampled_planar_log", nl, out, nr, in);
    }},
    {"hacapk.charge_gram.build", ChargeGramBuild},
    {"hacapk.bem.create", HACApKBoundaryCreate<false>},
    {"hacapk.bem.build", HACApKBoundaryBuild<false>},
    {"hacapk.bem.matvec", HACApKBoundaryMatVec<false>},
    {"hacapk.bem.info", HACApKBoundaryInfo<false>},
    {"hacapk.bem.destroy", HACApKBoundaryDestroy<false>},
    {"hacapk.peec.create", HACApKBoundaryCreate<true>},
    {"hacapk.peec.build", HACApKBoundaryBuild<true>},
    {"hacapk.peec.matvec", HACApKBoundaryMatVec<true>},
    {"hacapk.peec.info", HACApKBoundaryInfo<true>},
    {"hacapk.peec.destroy", HACApKBoundaryDestroy<true>},
    {"hacapk.charge_gram.create_monopole", ChargeGramCreateMonopole},
    {"hacapk.charge_gram.destroy", ChargeGramDestroy},
    {"hacapk.charge_gram.entry", ChargeGramEntry},
    {"hacapk.charge_gram.info", ChargeGramInfo},
    {"hacapk.charge_gram.matvec", ChargeGramMatVec},
    {"hacapk.charge_gram.matvec_transpose", ChargeGramMatVec},
    {"hacapk.charge_gram.matvec_sym", ChargeGramMatVec},
};

constexpr Route hdiv_routes[] = {
    {"hdiv.field_evaluator.as_coefficient", HDivFieldAsCoefficient},
    {"hdiv.field_evaluator.candidate_algorithm", HDivFieldCandidateAlgorithm},
    {"hdiv.field_evaluator.destroy", HDivFieldDestroy},
    {"hdiv.field_evaluator.field", HDivFieldField},
    {"hdiv.field_evaluator.field_gradient", HDivFieldGradient},
    {"hdiv.field_evaluator.last_algorithm", HDivFieldLastAlgorithm},
    {"hdiv.field_evaluator.stats", HDivFieldStats},
    {"hdiv.planar_evaluator.as_coefficient", PlanarFieldAsCoefficient},
    {"hdiv.planar_evaluator.az", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        PlanarFieldEvaluate("hdiv.planar_evaluator.az", nl, out, nr, in);
    }},
    {"hdiv.planar_evaluator.destroy", PlanarFieldDestroy},
    {"hdiv.planar_evaluator.field", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        PlanarFieldEvaluate("hdiv.planar_evaluator.field", nl, out, nr, in);
    }},
    {"hdiv.planar_evaluator.stats", PlanarFieldStats},
    {"hdiv.field_evaluator.from_tet", HDivFieldFromTet},
    {"hdiv.field_evaluator.from_curved_tet", HDivFieldFromCurvedTet},
    {"hdiv.planar_evaluator.create", PlanarFieldCreate},
    {"hdiv.field_evaluator.from_cloud", HDivFieldFromCloud},
    {"hdiv.affine_cell_self_energy_shape_derivative", AffineCellSelfEnergyShapeDerivative},
};

constexpr Route hybrid_vim_routes[] = {
    {"hybrid_vim.solve", HybridSolve},
    {"hybrid_vim.schur", HybridSchur},
    {"hybrid_vim.skin_impedance", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.skin_impedance", nl, out, nr, in); }},
    {"hybrid_vim.sibc_admittance_tail", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.sibc_admittance_tail", nl, out, nr, in); }},
    {"hybrid_vim.sibc_termination_impedance", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.sibc_termination_impedance", nl, out, nr, in); }},
    {"hybrid_vim.sibc_termination_admittance", +[](int nl, mxArray** out, int nr, const mxArray** in) { HybridScalar("hybrid_vim.sibc_termination_admittance", nl, out, nr, in); }},
};

constexpr Route ngsolve_routes[] = {
    {"ngsolve.bilinear_form.create", NGSolveBilinearFormCreate},
    {"ngsolve.bilinear_form.create_boundary_from_coefficient", NGSolveBilinearFormCreateBoundaryFromCoefficient},
    {"ngsolve.bilinear_form.create_from_coefficient", NGSolveBilinearFormCreateFromCoefficient},
    {"ngsolve.bilinear_form.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.bilinear_form.destroy requires one handle"); DestroyBilinearForm(Handle(in[1])); }},
    {"ngsolve.bilinear_form.info", NGSolveBilinearFormInfo},
    {"ngsolve.bilinear_form.matrix", NGSolveBilinearFormMatrix},
    {"ngsolve.coefficient_function.add", +[](int nl, mxArray** out, int nr, const mxArray** in) { NGSolveCoefficientBinary("ngsolve.coefficient_function.add", nl, out, nr, in); }},
    {"ngsolve.coefficient_function.component", NGSolveCoefficientComponent},
    {"ngsolve.coefficient_function.constant_create", NGSolveCoefficientConstantCreate},
    {"ngsolve.coefficient_function.coordinates_create", NGSolveCoefficientCoordinatesCreate},
    {"ngsolve.coefficient_function.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.coefficient_function.destroy requires one handle"); DestroyCoefficient(Handle(in[1])); }},
    {"ngsolve.coefficient_function.evaluate", NGSolveCoefficientEvaluate},
    {"ngsolve.coefficient_function.info", NGSolveCoefficientInfo},
    {"ngsolve.coefficient_function.multiply", +[](int nl, mxArray** out, int nr, const mxArray** in) { NGSolveCoefficientBinary("ngsolve.coefficient_function.multiply", nl, out, nr, in); }},
    {"ngsolve.coefficient_function.scale", NGSolveCoefficientScale},
    {"ngsolve.coefficient_function.subtract", +[](int nl, mxArray** out, int nr, const mxArray** in) { NGSolveCoefficientBinary("ngsolve.coefficient_function.subtract", nl, out, nr, in); }},
    {"ngsolve.fespace.create", NGSolveFESpaceCreate},
    {"ngsolve.fespace.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.fespace.destroy requires one handle"); DestroyFESpace(Handle(in[1])); }},
    {"ngsolve.fespace.free_dofs", NGSolveFESpaceFreeDofs},
    {"ngsolve.fespace.info", NGSolveFESpaceInfo},
    {"ngsolve.grid_function.as_coefficient", NGSolveGridFunctionAsCoefficient},
    {"ngsolve.grid_function.create", NGSolveGridFunctionCreate},
    {"ngsolve.grid_function.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.grid_function.destroy requires one handle"); DestroyGridFunction(Handle(in[1])); }},
    {"ngsolve.grid_function.from_fespace", NGSolveGridFunctionFromFESpace},
    {"ngsolve.grid_function.info", NGSolveGridFunctionInfo},
    {"ngsolve.grid_function.interpolate", NGSolveGridFunctionInterpolate},
    {"ngsolve.grid_function.set_vector", NGSolveGridFunctionSetVector},
    {"ngsolve.grid_function.vector", NGSolveGridFunctionVector},
    {"ngsolve.grid_function.vector_handle", NGSolveGridFunctionVectorHandle},
    {"ngsolve.linear_form.create", NGSolveLinearFormCreate},
    {"ngsolve.linear_form.create_boundary_from_coefficient", NGSolveLinearFormCreateBoundaryFromCoefficient},
    {"ngsolve.linear_form.create_from_coefficient", NGSolveLinearFormCreateFromCoefficient},
    {"ngsolve.linear_form.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.linear_form.destroy requires one handle"); DestroyLinearForm(Handle(in[1])); }},
    {"ngsolve.linear_form.info", NGSolveLinearFormInfo},
    {"ngsolve.linear_form.vector", NGSolveLinearFormVector},
    {"ngsolve.matrix.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.matrix.destroy requires one handle"); DestroyMatrix(Handle(in[1])); }},
    {"ngsolve.matrix.diagonal_preconditioner", NGSolveMatrixDiagonalPreconditioner},
    {"ngsolve.matrix.info", NGSolveMatrixInfo},
    {"ngsolve.matrix.inverse", NGSolveMatrixInverse},
    {"ngsolve.matrix.matvec", NGSolveMatrixMatVec},
    {"ngsolve.matrix.matvec_into", NGSolveMatrixMatVecInto},
    {"ngsolve.matrix.projected_create", NGSolveProjectedMatrixCreate},
    {"ngsolve.matrix.reduced_block_create", NGSolveReducedBlockMatrixCreate},
    {"ngsolve.matrix.term_count", NGSolveMatrixTermCount},
    {"ngsolve.matrix.values", NGSolveMatrixValues},
    {"ngsolve.matrix.vector", NGSolveMatrixVector},
    {"ngsolve.matrix_dump", NGSolveMatrixDump},
    {"ngsolve.mesh.create", NGSolveMeshCreate},
    {"ngsolve.mesh.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.mesh.destroy requires one handle"); DestroyMesh(Handle(in[1])); }},
    {"ngsolve.mesh.info", NGSolveMeshInfo},
    {"ngsolve.mesh.set_deformation", NGSolveMeshSetDeformation},
    {"ngsolve.mesh.trafo_quality", NGSolveMeshTrafoQuality},
    {"ngsolve.mesh.unset_deformation", NGSolveMeshUnsetDeformation},
    {"ngsolve.radia_field.as_voxel_coefficient", NGSolveRadiaFieldAsVoxelCoefficient},
    {"ngsolve.radia_field.cache_stats", NGSolveRadiaFieldCacheStats},
    {"ngsolve.radia_field.clear_cache", NGSolveRadiaFieldClearCache},
    {"ngsolve.radia_field.create", NGSolveRadiaFieldCreate},
    {"ngsolve.radia_field.info", NGSolveRadiaFieldInfo},
    {"ngsolve.radia_field.prepare_cache", NGSolveRadiaFieldPrepareCache},
    {"ngsolve.radia_field.set_memoize", NGSolveRadiaFieldSetMemoize},
    {"ngsolve.solver.create", NGSolveSolverCreate},
    {"ngsolve.solver.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.solver.destroy requires one handle"); DestroySolver(Handle(in[1])); }},
    {"ngsolve.solver.info", NGSolveSolverInfo},
    {"ngsolve.solver.solve", NGSolveSolverSolve},
    {"ngsolve.space_info", SpaceInfo},
    {"ngsolve.vector.axpy", NGSolveVectorAxpy},
    {"ngsolve.vector.copy", NGSolveVectorCopy},
    {"ngsolve.vector.destroy", +[](int nl, mxArray**, int nr, const mxArray** in) { CheckArity(nr, 2, nl, 0, "ngsolve.vector.destroy requires one handle"); DestroyVector(Handle(in[1])); }},
    {"ngsolve.vector.dot", NGSolveVectorDot},
    {"ngsolve.vector.info", NGSolveVectorInfo},
    {"ngsolve.vector.norm", NGSolveVectorNorm},
    {"ngsolve.vector.scale", NGSolveVectorScale},
    {"ngsolve.vector.set_values", NGSolveVectorSetValues},
    {"ngsolve.vector.set_zero", NGSolveVectorSetZero},
    {"ngsolve.vector.values", NGSolveVectorValues},
};

constexpr Route radia_routes[] = {
    {"radia.ObjCnt", RadiaObjectContainer},
    {"radia.ObjAddToCnt", RadiaObjectContainerAdd},
    {"radia.ObjCntSize", RadiaObjectContainerSize},
    {"radia.ObjCntStuf", RadiaObjectContainerMembers},
    {"radia.ObjDpl", RadiaObjectDuplicate},
    {"radia.ObjFlmCur", RadiaObjectFilament},
    {"radia.ObjSetM", RadiaObjectSetMagnetization},
    {"radia.ObjM", RadiaObjectMagnetization},
    {"radia.TrfTrsl", RadiaTranslation},
    {"radia.TrfRot", RadiaRotation},
    {"radia.TrfInv", RadiaInversion},
    {"radia.TrfCmbL", RadiaTransformInPlace<RadTrfCmbL>},
    {"radia.TrfCmbR", RadiaTransformInPlace<RadTrfCmbR>},
    {"radia.TrfOrnt", RadiaTransformInPlace<RadTrfOrnt>},
    {"radia.MatLin", RadiaLinearMaterial},
    {"radia.MatPM", RadiaPermanentMaterial},
    {"radia.MatSatIsoFrm", RadiaIsotropicFormula},
    {"radia.MatSatIsoTab", RadiaMaterialTable<false>},
    {"radia.MatSatLamFrm", RadiaLaminatedFormula},
    {"radia.MatSatLamTab", RadiaMaterialTable<true>},
    {"radia.MatSatAniso", RadiaAnisotropicFormula},
    {"radia.MatMvsH", RadiaEvaluateMaterial},
    {"radia.MatApl", RadiaTransformInPlace<RadMatApl>},
    {"radia.SolverConfig", RadiaSetSolverConfig},
    {"radia.GetSolverConfig", RadiaGetSolverConfig},
    {"radia.GetSolveStats", RadiaSolveStatistics},
    {"radia.ObjThckPgn", RadiaExtrudedPolygon},
    {"radia.ObjArcPgnMag", RadiaArcPolygon},
    {"radia.ObjArcCur", RadiaCurvedCurrent<RadObjArcCur>},
    {"radia.ObjRaceTrk", RadiaCurvedCurrent<RadObjRaceTrk>},
    {"radia.ObjCylMag", RadiaCylinder},
    {"radia.ObjTetrahedron", RadiaTetrahedralObject<false>},
    {"radia.ObjTetrahedronCurrent", RadiaTetrahedralObject<true>},
    {"radia.ObjHexahedron", RadiaHexahedron},
    {"radia.ObjWedge", RadiaWedge},
    {"radia.ObjPyramid", RadiaPyramid},
    {"radia.Fld", RadiaObjectField},
    {"radia.FldFrcShpRtg", RadiaForceRectangle},
    {"radia.FldFrc", RadiaFieldForce},
    {"radia.FldLst", RadiaFieldOnLine<true>},
    {"radia.FldInt", RadiaFieldOnLine<false>},
    {"radia.ObjGeoVol", RadiaObjectVolume},
    {"radia.ObjDegFre", RadiaObjectDegreesOfFreedom},
    {"radia.ObjScaleCur", RadiaObjectScaleCurrent},
    {"radia.ObjRecCur", RadiaObjectRecCur},
    {"radia.UtiDel", RadiaObjectDelete},
    {"radia.UtiDelAll", RadiaObjectDeleteAll},
    {"radia.PlanarChargeAz", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarChargeAz", nl, out, nr, in);
    }},
    {"radia.PlanarChargeField", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarChargeField", nl, out, nr, in);
    }},
    {"radia.PlanarMaxwellForceCircle", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarMaxwellForceCircle", nl, out, nr, in);
    }},
    {"radia.PlanarMaxwellTorqueCircle", +[](int nl, mxArray** out, int nr, const mxArray** in) {
        RadiaPlanar("radia.PlanarMaxwellTorqueCircle", nl, out, nr, in);
    }},
};

constexpr Route simulink_routes[] = {
    {"simulink.state_space.create", SimulinkStateSpaceCreate},
    {"simulink.state_space.info", SimulinkStateSpaceInfo},
    {"simulink.state_space.output", SimulinkStateSpaceOutput},
    {"simulink.state_space.update", SimulinkStateSpaceUpdate},
    {"simulink.state_space.step", SimulinkStateSpaceStep},
    {"simulink.state_space.snapshot", SimulinkStateSpaceSnapshot},
    {"simulink.state_space.restore", SimulinkStateSpaceRestore},
    {"simulink.state_space.reset", SimulinkStateSpaceReset},
    {"simulink.state_space.destroy", SimulinkStateSpaceDestroy},
};

constexpr Route sparsesolv_routes[] = {
    {"sparsesolv.ams", SparseSolvAMS},
    {"sparsesolv.cocr", SparseSolvCOCR},
    {"sparsesolv.ic", SparseSolvIC},
    {"sparsesolv.iccg", SparseSolvICCG},
};

constexpr Route stream_routes[] = {
    {"stream.aca_tsvd", StreamACATSVD},
};

template <std::size_t... sizes>
auto MakeRouteLookup(const Route (&...families)[sizes]) {
    std::array<Route, (sizes + ...)> lookup{};
    auto next = lookup.begin();
    ((next = std::copy(std::begin(families), std::end(families), next)), ...);
    std::sort(lookup.begin(), lookup.end(), [](const Route& left, const Route& right) {
        return std::string_view(left.command) < std::string_view(right.command);
    });
    return lookup;
}

const auto& RouteLookup() {
    static const auto lookup = MakeRouteLookup(
        beam_routes,
        bem_routes,
        biot_savart_routes,
        energy_stop_routes,
        equivalence_routes,
        evrs_routes,
        hacapk_routes,
        hdiv_routes,
        hybrid_vim_routes,
        ngsolve_routes,
        radia_routes,
        simulink_routes,
        sparsesolv_routes,
        stream_routes);
    return lookup;
}
