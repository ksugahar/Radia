args = Rest[$ScriptCommandLine];
If[Length[args] != 2, Exit[2]];
input = Import[args[[1]], "RawJSON"];
Clear[s,q];
cylinder[s_] := 2 BesselI[1,Sqrt[s]]/(Sqrt[s] BesselI[0,Sqrt[s]]);
sphere[s_] := 3 BesselI[3/2,Sqrt[s]]/(Sqrt[s] BesselI[1/2,Sqrt[s]]);
slab[s_] := Tanh[Sqrt[s]]/Sqrt[s];
pair[z_] := N[{Re[z], Im[z]}, 17];
frequencies = SetPrecision[input["omega"], 45];
small = SetPrecision[input["small"], 45];
ref = AssociationMap[Function[name, With[{fn = ToExpression[name]},
 <|"harmonic" -> (pair[fn[I #]]& /@ frequencies),
   "small" -> (N[fn[#],30]& /@ small),
   "moments" -> N[Table[SeriesCoefficient[fn[q^2], {q,0,2 j}],
     {j,0,input["degree"]}],30]|>]], {"cylinder","sphere","slab"}];
Export[args[[2]],ref,"RawJSON"];
