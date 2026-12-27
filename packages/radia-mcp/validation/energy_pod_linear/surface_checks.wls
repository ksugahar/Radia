Clear[a,b,c,d,f,g,q,k,h,ell,mu,sigma,s,area];
den = d-c b/a;
y = (g-c f/a)/den;
x = (f-b y)/a;
block = k q/(q^2+h);
profile = Cosh[q (x0-ell/2)]/Cosh[q ell/2]-1;
checks = {
 Together[a x+b y-f] === 0,
 Together[c x+d y-g] === 0,
 Together[b-a (b/a)] === 0,
 Limit[block,q->0] === 0,
 Limit[q block,q->Infinity] === k,
 Simplify[(block+ (block /. q -> -q))/2] === 0,
 SeriesCoefficient[block,{q,0,1}] === k/h,
 TrueQ[FullSimplify[ComplexExpand[Re[block /. q -> (1+I) Sqrt[w/2]]] > 0,
   k>0 && h>0 && w>0]],
 Simplify[profile-(profile /. q -> -q)] === 0,
 TrueQ[FullSimplify[
   area sigma Integrate[Exp[-Sqrt[s mu sigma] z],{z,0,Infinity},
     Assumptions -> s>0 && mu>0 && sigma>0] == area Sqrt[sigma/mu]/Sqrt[s],
   area>0 && s>0 && mu>0 && sigma>0]]
};
Print[checks];
Exit[If[And@@checks,0,1]];
