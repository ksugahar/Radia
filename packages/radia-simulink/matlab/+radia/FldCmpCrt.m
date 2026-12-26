function FldCmpCrt(prcB, prcA, prcTrjCrd, prcTrjAng)
%FLDCMPCRT Set absolute field-computation accuracy criteria.

radia.internal.callMex('radia.FldCmpCrt', double(prcB), double(prcA), ...
    double(prcTrjCrd), double(prcTrjAng));
end
