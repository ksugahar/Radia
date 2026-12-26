(* General degree-seven extension of the parity-respecting degree-six
   oracle. Taylor coefficients (without factorials) are integrated as a
   triangular variational ODE with 30-digit arithmetic. *)
Clear[x, px, y, py, zeta, delta, e, s, w, wf];
coordinates = {x, px, y, py, zeta, delta};
h = 1/15; beta = 4/5; length = 1/10;
aS = -h x + Sum[If[EvenQ[j] && i+j >= 2,
    (-1)^(i+j) (3 i+2 j+2)/(13+7 i+5 j) x^i y^j, 0], {i, 0, 7}, {j, 0, 7-i}];
aY = Sum[If[OddQ[j],
    (-1)^(i+j+1) (2 i+3 j+1)/(11+5 i+7 j) x^i y^j, 0], {i, 0, 7}, {j, 0, 7-i}];
parent = -(1+h x) Sqrt[(1+delta)^2-px^2-(py-aY)^2] - aS +
    Sqrt[(1+delta)^2+1/beta^2-1]/beta;
ham = Expand[Normal[Series[parent /. Thread[coordinates -> e coordinates], {e, 0, 7}]]];
If[Coefficient[ham, e, 1] =!= 0, Exit[1]];
h7 = Coefficient[ham, e, 7];
jetHamiltonian = ham /. e -> 1;
gradient = D[jetHamiltonian, #] & /@ coordinates;
rhs = gradient[[{2, 1, 4, 3, 6, 5}]] {1,-1,1,-1,-1,1};

(* Generate the variational equations by truncated convolution of the
   monomials of each component of the Hamiltonian vector field. *)
wSymbols = Array[w, {6, 6}];
seriesMultiply[a_, b_] := Table[Sum[a[[j]] b[[k-j+1]], {j, 1, k}], {k, 1, 7}];
unit = {1,0,0,0,0,0,0};
axisSeries = Prepend[#, 0] & /@ Transpose[wSymbols];
powers = Table[NestList[Function[value, seriesMultiply[value, axisSeries[[axis]]]], unit, 6],
    {axis, 1, 6}];
variations[expression_] := Module[{rules = CoefficientRules[expression, coordinates]},
    If[rules === {}, ConstantArray[0, 6],
        Rest[Total[Function[rule, Last[rule] Fold[seriesMultiply, unit,
            Table[powers[[axis, rule[[1, axis]]+1]], {axis, 1, 6}]]] /@ rules]]]];
jetRHS = Transpose[variations /@ rhs];

functions = Array[wf, {6, 6}];
calls = Map[#[s] &, functions, {2}];
equations = Thread[Flatten[D[calls, s]] ==
    (Flatten[jetRHS] /. Thread[Flatten[wSymbols] -> Flatten[calls]])];
probe = {1, 1/2, -1/3, 1/4, 1/5, -1/6};
initial = Thread[Flatten[calls /. s -> 0] ==
    Flatten[Prepend[ConstantArray[0, {5, 6}], probe]]];
solution = First[NDSolve[Join[equations, initial], Flatten[functions], {s, 0, length},
    WorkingPrecision -> 30, AccuracyGoal -> 24, PrecisionGoal -> 24, MaxSteps -> 100000]];
output = calls /. solution /. s -> length;
numeric[value_] := If[Abs[value] < 10^-27, 0, N[value, MachinePrecision]];
data = <|
    "h7_direction" -> numeric[h7 /. Thread[coordinates -> probe]],
    "map_taylor" -> Map[numeric, output, {2}]
|>;
If[!MatrixQ[data["map_taylor"], NumberQ], Exit[1]];
Export[FileNameJoin[{DirectoryName[$InputFileName], "general_reference.json"}], data, "RawJSON"];
