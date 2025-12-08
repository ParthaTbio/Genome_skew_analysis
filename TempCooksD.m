function [n, r2, p_val] = TempCooksD(X, Y)
% TEMPCOOKSD  Compute Cook's distance and refit after removing influential points.
%   [D, r2, p_val] = TempCooksD(X, Y)
%
%   X, Y   : column vectors of equal length (predictor and response)
%   D      : Cook's distance for each original data point
%   r2     : R^2 of OLS regression after removing points with D > 4/(n-2)
%   p_val  : p-value for the slope (from regress) after removal
%
%   Threshold used: D > 4/(n - 2)

    % ensure column vectors
    X = X(:);
    Y = Y(:);

    % design matrix (intercept + predictor)
    Xmat = [ones(size(X)) X];

    % fit OLS regression on full data
    [~,~,r] = regress(Y, Xmat);

    n = length(Y);
    p = size(Xmat, 2);   % number of parameters (2 for simple regression)

    % Hat matrix diagonal (leverages)
    H = Xmat * ((Xmat' * Xmat) \ Xmat');
    h = diag(H);

    % mean squared error
    MSE = sum(r.^2) / (n - p);

    % Cook's distance formula
    D = (r.^2 ./ (p * MSE)) .* (h ./ (1 - h).^2);

    % ==== Remove influential points: D > 4/(n-2) ====
    thresh = 4 / (n - 2);
    keep   = D <= thresh;

    % If too few points remain, return NaNs for r2 and p
    if sum(keep) < p + 1   % need at least p+1 points to fit
        warning('Too few points left after Cook''s distance filtering. Returning NaNs for r2 and p_val.');
        r2    = NaN;
        p_val = NaN;
        return;
    end

    % Refit regression on filtered data
    X_f = X(keep);
    Y_f = Y(keep);
    Xmat_f = [ones(size(X_f)) X_f];

    [~,~,~,~,stats] = regress(Y_f, Xmat_f);
    % stats = [R2, F, p, error_var]
    n = length(Y_f);
    r2    = stats(1);
    p_val = stats(3);
end
