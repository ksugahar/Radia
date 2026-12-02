function evaluate = compileHCurlEddyFosterInterpolation(family, method, extrapolation)
%COMPILEHCURLEDDYFOSTERINTERPOLATION Prepare shared-mode operators once.
if ~isfield(family, "schema") || family.schema ~= "radia.hcurl.eddy_foster.family.v1" || ...
        ~isfield(family, "shared_modes") || ~family.shared_modes
    error("radia:simulink:HCurlFosterFamily", ...
        "family must come from loadHCurlEddyFosterFamily or makeHCurlEddyFosterFamily.");
end
if strlength(method) == 0
    method = family.interpolation;
end
if strlength(extrapolation) == 0
    extrapolation = family.extrapolation;
end
if ~ismember(method, ["nearest", "linear", "pchip"]) || ...
        ~ismember(extrapolation, ["error", "clamp"])
    error("radia:simulink:HCurlFosterFamily", "unsupported interpolation policy.");
end

positions = family.positions_m;
count = numel(positions);
portPP = [];
forcePP = [];
if method == "pchip" && count > 1
    portPP = pchip(positions, reshape(family.modal_port_rhs, [], count));
    forcePP = pchip(positions, reshape(family.force_operator, [], count));
end
evaluate = @operators;

    function [Bm, K, source, query] = operators(height_m)
        if ~isscalar(height_m) || ~isfinite(height_m)
            error("radia:simulink:HCurlFosterFamily", "height_m must be finite.");
        end
        query = height_m;
        if query < positions(1) || query > positions(end)
            if extrapolation == "error"
                error("radia:simulink:HCurlFosterExtrapolation", ...
                    "height_m is outside the Foster family range.");
            end
            query = min(max(query, positions(1)), positions(end));
        end

        [Bm, K, source] = localOperators(family, positions, query, method, portPP, forcePP);
    end
end

function [Bm, K, source] = localOperators(family, positions, query, method, portPP, forcePP)
count = numel(positions);
if method == "nearest" || count == 1
    [~, index] = min(abs(positions - query));
    Bm = family.modal_port_rhs(:, :, index);
    K = family.force_operator(:, :, :, index);
    source = positions(index);
    return
end
if method == "linear"
    upper = find(positions >= query, 1, "first");
    if upper == 1
        lower = 1;
        alpha = 0.0;
    else
        lower = upper - 1;
        alpha = (query - positions(lower)) / (positions(upper) - positions(lower));
    end
    Bm = (1 - alpha) * family.modal_port_rhs(:, :, lower) + ...
        alpha * family.modal_port_rhs(:, :, upper);
    K = (1 - alpha) * family.force_operator(:, :, :, lower) + ...
        alpha * family.force_operator(:, :, :, upper);
    source = [positions(lower), positions(upper)];
    return
end
nState = family.state_order;
nPort = family.port_count;
Bm = reshape(ppval(portPP, query), nState, nPort);
K = reshape(ppval(forcePP, query), 3, nState, nPort);
source = [positions(1), positions(end)];
end
