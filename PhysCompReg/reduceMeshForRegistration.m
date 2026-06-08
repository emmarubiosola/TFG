function Mred = reduceMeshForRegistration(M, reductionFactor)
%REDUCEMESHFORREGISTRATION Reduce mesh resolution for registration.
%
% Inputs:
%   M               : mesh with fields Points and ConnectivityList
%   reductionFactor : fraction of faces to keep, e.g. 0.05, 0.10 or 0.20
%
% Output:
%   Mred            : reduced mesh with fields Points and ConnectivityList

    if reductionFactor <= 0 || reductionFactor > 1
        error('reductionFactor must be in the interval (0, 1].');
    end

    [Fred, Vred] = reducepatch(M.ConnectivityList, M.Points, reductionFactor);

    Mred.Points = Vred;
    Mred.ConnectivityList = Fred;
end