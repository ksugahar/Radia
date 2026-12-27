args = Rest[$ScriptCommandLine];
If[Length[args] != 2, Exit[2]];
input = Import[args[[1]], "RawJSON"];
formula = InverseLaplaceTransform[c/s^(3/2), s, t];
If[! TrueQ[FullSimplify[formula == 2 c Sqrt[t/Pi], t > 0]], Exit[1]];
reference = (N[formula /. {c -> input["coefficient"], t -> #}, 17] &) /@ input["times"];
Export[args[[2]], reference, "RawJSON"];
