function [hRe, hIm] = hFromSegmentsComplex(segments, obs, currentRe, currentIm, nThreads)
%HFROMSEGMENTSCOMPLEX Evaluate complex H from finite segments using the CPU MEX.
% segments is N-by-2-by-3, obs is M-by-3, and currents have N entries.

arguments
    segments (:,2,3) double {mustBeReal}
    obs (:,3) double {mustBeReal}
    currentRe double {mustBeReal}
    currentIm double {mustBeReal}
    nThreads (1,1) double {mustBeInteger, mustBePositive} = 1
end

if exist('radia_mex','file') ~= 3
    error('radia:cpuField:MissingMex', 'The Radia CPU field MEX is required.');
end
packed = reshape(permute(segments, [1 3 2]), size(segments,1), 6);
[hRe, hIm] = radia_mex('biot_savart.h_segments_complex','cpu',packed, obs, currentRe, currentIm, nThreads);
end
