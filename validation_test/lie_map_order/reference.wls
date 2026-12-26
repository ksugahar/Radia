(* Degree-seven extension on the invariant midplane of a straight
   normal multipole with field jet By = x^6 on the midplane. The exact kinetic Hamiltonian
   is retained.  At degree six the new gradient is transported by the
   linear drift only, by variation of constants. *)
Clear[x, p, d, e, s, l];
l = 1/8;
h = -Sqrt[(1 + d)^2 - p^2] + 1 + d + x^7/7;
series = Expand[Normal[Series[h /. {x -> e x, p -> e p, d -> e d}, {e, 0, 7}]]];
h7 = Coefficient[series, e, 7];
dp6 = Integrate[-(x + s p)^6, {s, 0, l}];
dx6 = Integrate[-(l - s) (x + s p)^6, {s, 0, l}];
(* Pull back the input by the inverse linear map (R acts first).
   Matching the new homogeneous vector field gives the f7 correction. *)
f7 = Expand[Integrate[(x + (s-l) p)^7/7, {s, 0, l}]];
data = <|
  "h_x7" -> N[Coefficient[h7 /. {p -> 0, d -> 0}, x, 7]],
  "map_px_from_px6" -> N[Coefficient[Expand[dp6 /. x -> 0], p, 6]],
  "map_x_from_x6" -> N[Coefficient[Expand[dx6 /. p -> 0], x, 6]],
  "reconstructed_px_from_px6" -> N[Coefficient[Expand[dp6 /. x -> 0], p, 6]],
  "f7_x7" -> N[Coefficient[f7 /. p -> 0, x, 7]],
  "f7_x6px" -> N[Coefficient[Coefficient[f7, p, 1], x, 6]]
|>;
Export[FileNameJoin[{DirectoryName[$InputFileName], "reference.json"}], data, "RawJSON"];
