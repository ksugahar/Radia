(* Dimensionless half slab, P1 elements, backward Euler. *)
$HistoryLength = 0;
$IterationLimit = Infinity;
SetSystemOptions["ParallelOptions" -> {"MKLThreadNumber" -> 6, "ParallelThreadNumber" -> 6}];
n = 100; dx = 1./n; steps = 60; dt = 1./steps; sigma = 1.;
g = N[Table[(Boole[i == j] - Boole[i - 1 == j])/dx, {i,n}, {j,n}]];
mass = N[Table[dx Switch[Abs[i-j], 0, If[i==n, 2, 4], 1, 1, _, 0]/6,
  {i,n}, {j,n}]];
port = N[UnitVector[n,n]];
h[b_] := 9 b - 8 ArcTan[b];
tangent[b_] := 1 + 8 b^2/(1+b^2);
energy[b_] := Total[4.5 b^2 - 8 b ArcTan[b] + 4 Log[1+b^2]] dx;
materialHessian[d_, b_] := dx Transpose[d].MapThread[Times, {tangent[b], d}];
stiff[b_] := materialHessian[g,b];
symmetric[a_] := (a+Transpose[a])/2;

(* Each solve uses Euclidean-orthonormal coordinates for numerical conditioning. *)
solve[v_, old_, drive_, shift_] := Module[
  {d = g.v, p = port.v, m, q, b, r, jac, step, alpha, history = {},
   linear = 0., objective, k = 0},
  m = shift Transpose[v].mass.v;
  q = Transpose[v].old;
  objective[z_] := energy[d.z] + (z-Transpose[v].old).m.(z-Transpose[v].old)/2 - drive p.z;
  While[True,
    b = d.q;
    r = dx h[b].d + m.(q-Transpose[v].old) - drive p;
    jac = symmetric[materialHessian[d,b] + m];
    AppendTo[history, Min[Eigenvalues[jac]]];
    If[Norm[r] <= 10^-9 (1+Abs[drive]), Break[]];
    If[k >= 40, Print["Newton failed", {drive, Norm[r]}]; Exit[1]];
    step = LinearSolve[jac, -r];
    linear = Max[linear, Norm[jac.step+r]/Norm[r]];
    If[linear > 10^-6, Print["Linear solve failed"]; Exit[1]];
    alpha = 1.;
    While[objective[q+alpha step] > objective[q] + 10^-4 alpha r.step +
      10^-13 (1+Abs[objective[q]]),
      alpha /= 2; If[alpha < 10^-8, Print["Line search failed"]; Exit[1]]];
    q += alpha step; k++;
  ];
  {v.q, k, Min[history], linear}
];

zero = ConstantArray[0.,n]; full = N[IdentityMatrix[n]];
trajectory[v_, amplitude_, count_:Automatic] := Module[{old = zero, out, loss, violation,
  drive, delta, rows, states},
  rows = Table[
    drive = amplitude Sin[2 Pi j/steps];
    out = solve[v, old, drive, sigma/dt];
    delta = out[[1]] - old;
    loss = sigma/dt delta.mass.delta;
    violation = energy[g.out[[1]]] - energy[g.old] + loss - drive port.delta;
    old = out[[1]];
    Append[out, {loss, violation}],
    {j,If[count === Automatic, 2 steps, count]}];
  states = rows[[All,1]];
  {states, rows[[All,2;;4]], Total[Take[rows[[All,5,1]], -Min[Length[rows],steps]]],
   Max[rows[[All,5,2]]], rows[[All,5,2]]}
];
static[v_, drives_] := solve[v,zero,#,0.] & /@ drives;

training = {0.15, 3., 12., 27.};
holdout = {0.3, 20.};
staticTrain = {-27., -18., -9., -3., -0.15, 0.15, 3., 9., 18., 27.};
staticTest = {-24., -10., -0.3, 0.3, 10., 24.};
Print["Collecting training snapshots"];
trainingRuns = trajectory[full,#]& /@ training;
snapshots = Transpose[Join[static[full,staticTrain][[All,1]],
  Flatten[trainingRuns[[All,1,2;; ;;2]],1]]];
{u,s,right} = SingularValueDecomposition[snapshots];
singular = Diagonal[s];
rank = Count[singular, x_ /; x > 10^-10 First[singular]];
If[rank < 15, Print["Too few numerical modes", rank]; Exit[1]];
span = u[[All,1;;rank]];
samples = Transpose[snapshots];
k0 = stiff[zero];
fixedStep = 16;
metrics = <|"euclidean"->full, "k0"->k0,
  "fixed_tangent"->stiff[g.trainingRuns[[-1,1,fixedStep]]],
  "mean_tangent"->Mean[stiff[g.#]& /@ samples], "conductivity_mass"->sigma mass,
  "shifted"->(k0+sigma mass/dt)|>;

basis[metric_] := Module[{c, left, values, vectors, modes, q, r},
  c = Quiet[Check[CholeskyDecomposition[symmetric[Transpose[span].metric.span]], $Failed]];
  If[c === $Failed, Print["POD metric factorization failed"]; Exit[1]];
  {left,values,vectors} = SingularValueDecomposition[c.Transpose[span].snapshots];
  modes = span.LinearSolve[c,left[[All,1;;rank]]];
  {q,r} = QRDecomposition[modes];
  If[!MatrixQ[q, NumericQ], Print["POD QR failed"]; Exit[1]];
  Transpose[q[[1;;rank]]]
];

relative[x_, y_] := Norm[Flatten[x-y]]/Norm[Flatten[y]];
field[states_] := states.Transpose[g];
measure[run_, ref_] := <|
  "field_relative"->relative[field[run[[1]]],field[ref[[1]]]],
  "port_relative"->relative[run[[1]].port,ref[[1]].port],
  "odd_step_field_relative"->relative[field[run[[1,1;; ;;2]]],field[ref[[1,1;; ;;2]]]],
  "odd_step_port_relative"->relative[run[[1,1;; ;;2]].port,ref[[1,1;; ;;2]].port],
  "cycle_loss"->run[[3]], "reference_cycle_loss"->ref[[3]],
  "loss_relative"->Abs[run[[3]]/ref[[3]]-1],
  "max_balance_residual"->run[[4]],
  "max_newton_updates"->Max[run[[2,All,1]]],
  "mean_newton_updates"->Mean[N[run[[2,All,1]]]],
  "min_hessian_eigenvalue"->Min[run[[2,All,2]]],
  "max_linear_relative_residual"->Max[run[[2,All,3]]]|>;

Print["Computing full and snapshot-span holdouts"];
refs = trajectory[full,#]& /@ holdout;
referencePeaks = (Max[Abs[Flatten[field[#[[1]]]]]]&) /@ refs;
staticRef = static[full,staticTest][[All,1]];
baseline = trajectory[span,#]& /@ holdout;
baselineStatic = static[span,staticTest][[All,1]];
results = Association[KeyValueMap[Function[{name,metric}, Module[
  {v = basis[metric], vr, run, stat, rows, all},
  Print["Metric ",name];
  rows = Table[
    vr = v[[All,1;;k]];
    stat = static[vr,staticTest];
    <|"rank"->k, "transient"->MapThread[measure,{trajectory[vr,#]& /@ holdout,refs}],
      "static_field_relative"->relative[field[stat[[All,1]]],field[staticRef]],
      "static_port_relative"->relative[stat[[All,1]].port,staticRef.port],
      "static_max_newton_updates"->Max[stat[[All,2]]],
      "static_min_hessian_eigenvalue"->Min[stat[[All,3]]],
      "static_max_linear_relative_residual"->Max[stat[[All,4]]]|>,
    {k,15}];
  all = trajectory[v,#]& /@ holdout;
  name -> <|"rows"->rows,
    "all_modes_transient_state_relative"->MapThread[relative[#1[[1]],#2[[1]]]&, {all,baseline}],
    "all_modes_static_state_relative"->relative[static[v,staticTest][[All,1]],baselineStatic]|>
]],metrics]];

(* Both controls start at zero and take the same six load steps. *)
checkBasis = basis[k0][[All,1;;3]];
drives = Table[Last[holdout] Sin[2 Pi j/steps], {j,6}];
check = trajectory[checkBasis, Last[holdout], Length[drives]];
checkMass = sigma/dt Transpose[checkBasis].mass.checkBasis;
checkPort = port.checkBasis;
(* Replace magnetic storage by a concave quadratic. Keep the step Hessian SPD. *)
gamma = Min[Eigenvalues[symmetric[checkMass]]]/2;
mutationMatrix = checkMass - gamma IdentityMatrix[3];
qOld = ConstantArray[0.,3];
mutation = Table[
  rhs = checkMass.qOld + drive checkPort;
  qNew = LinearSolve[mutationMatrix,rhs];
  If[Norm[mutationMatrix.qNew-rhs]/Norm[rhs] > 10^-6, Exit[1]];
  dq = qNew-qOld;
  residual = -gamma (qNew.qNew-qOld.qOld)/2 + dq.checkMass.dq - drive checkPort.dq;
  qOld = qNew;
  {checkBasis.qNew,residual},
  {drive,drives}];
If[Max[mutation[[All,2]]] <= 0, Exit[1]];
record = <|"schema"->2,"elements"->n,"sigma"->sigma,"dt"->dt,
  "steps_per_cycle"->steps,"training_amplitudes"->training,"holdout_amplitudes"->holdout,
  "holdout_reference_peak_b"->referencePeaks,
  "fixed_tangent_amplitude"->Last[training],"fixed_tangent_step"->fixedStep,
  "training_static_drives"->staticTrain,"holdout_static_drives"->staticTest,
  "snapshot_count"->Length[samples],"snapshot_rank"->rank,"singular_values"->singular,
  "metrics"->results,
  "cross_check"-><|"basis"->checkBasis,"drives"->drives,"states"->check[[1]],
    "balance_residuals"->check[[5]], "mutation_gamma"->gamma,
    "mutated_states"->mutation[[All,1]], "mutated_balance_residuals"->mutation[[All,2]]|>|>;
json = ExportString[record,"RawJSON"];
If[json === $Failed, Exit[1]];
stream = OpenWrite[Last[$ScriptCommandLine], BinaryFormat->True];
BinaryWrite[stream, ToCharacterCode[StringReplace[json, "\r\n"->"\n"],"UTF8"]];
Close[stream];
