%% Excel file
filePath = "E:\Partha\data\SkewAnalysis\GrowthTime.xlsx";
nwkFile = "E:\Partha\data\SkewAnalysis\GrowthTime.nwk";

%% === 1. Read sheets ===
T_disparity = readtable(filePath, 'Sheet', 'Disparity');
T_data      = readtable(filePath, 'Sheet', 'Data');
T_MetaData  = readtable(filePath, 'Sheet', 'MetaData');

%% === 2. Merge tables on species_tax_id and keep the species column ===
% Keep the confounding factor as-is (string/cellstr) from MetaData
T = innerjoin(innerjoin(T_disparity, T_data, 'Keys', 'species_tax_id'), ...
    T_MetaData(:, {'species_tax_id', 'species'}), 'Keys', 'species_tax_id');

% Filter out Archaeon under column 'Domain'
T = T(~strcmpi(T.Domain, 'Archaeon'), :);

% Remove rows with missing sequence or digin data
T = rmmissing(T, 'DataVariables', {'L'});
% fid = fopen('species_list.txt','w'); fprintf(fid, '%s\n', T.species{:}); fclose(fid);

%% === 3. Compute metrics ===
T.log_doubling_h = log10(T.doubling_h);

% Slopes of left and right replichore (SL and SR)
T.SL = T.DL ./ T.L;
T.SR = T.DR ./ T.R;

% Metric 1: max(SL, SR) = max(Skew)
T.metric1 = max([T.SL, T.SR], [], 2);
T.log_metric1 = log10(T.metric1);

% Metric 2: max(L./SL, R./SR) = max(replichore length/skew)
T.metric2 = max([T.L ./ T.SL, T.R ./ T.SR], [], 2);
T.log_metric2 = log10(T.metric2);

%% === 4. Assign Lifestyle (vectorized) ===
T.Obligate_intracellular = string(T.Obligate_intracellular);
T.Free_living = string(T.Free_living);

Lifestyle = repmat("Host_dependency", height(T), 1);
Lifestyle(strcmpi(strtrim(T.Obligate_intracellular), "Yes")) = "Obligate_intracellular";
Lifestyle(strcmpi(strtrim(T.Free_living), "Yes")) = "Free_living";
T.Lifestyle = Lifestyle;

%% === 5. Define color maps ===
colorMap = containers.Map;
colorMap('Obligate_intracellular') = [226 149 120] ./ 255;
colorMap('Free_living') = [0 109 119] ./ 255;
colorMap('Host_dependency') = [131 197 190] ./ 255;


% --- Read tree ---
tree = phytreeread(nwkFile);

% remove species with zero branch length to avoid covariance matrix singularity
% allDists(50, 51, 69, 70 ) = 0  so either of the sisters are removed
tree = prune(tree, [50, 70]);  % manually removed species
[Vparent, leafNames] = computeCovariance2(tree);  %%%%%%%%%%%%%%%

% replace species name with leaf name as in TimeTree
S = readtable("E:\Partha\data\SkewAnalysis\SpeciesSynonyms.xlsx");
[tf, loc] = ismember(T.species, S.species);
T.species(tf) = S.leaf_name(loc(tf));

% filter and sort
leafIDs = string(leafNames); 
leafIDs = replace(leafIDs, "_", " ");   % convert to space-separated form
species = string(T.species);
[isPresent, idx] = ismember(leafIDs, species);
T = T(idx(isPresent), :);
leafNames = leafNames(isPresent);
Vparent  = Vparent(isPresent, isPresent);

% % Pagel's lambda transformation   
lambda = 0.9;   
Vparent = Vparent .* (lambda + (1 - lambda) * eye(size(Vparent)));

%Rescale the covariant matrix 
Sf = findDetScaleToOne(Vparent);   
Vparent = Vparent ./ Sf;


cats = categories(categorical(T.Lifestyle));
rows1 = ismember(T.Lifestyle, {'Host_dependency','Obligate_intracellular','Free_living'});
rows2 = ismember(T.Lifestyle, {'Host_dependency','Free_living'});
rows3 = strcmp(T.Lifestyle,'Free_living');




%% === 7. Linear regressions and scatter plot: max(replichore length/skew) vs Doubling time ===
PGLSvariables.X = T.log_metric2;
PGLSvariables.Y = T.log_doubling_h;

% 1. All classes
DataX = PGLSvariables.X(rows1); DataY = PGLSvariables.Y(rows1);
Data = [DataY DataX];
C = Vparent(rows1, rows1);

[rsq1, n1, slope1, SE1] =  RegGLS2(Data,[],[],C,0,0.05,1000);
[rsq1_OLS, n1_OLS, slope1_OLS, SE1_OLS] = OLSfit(DataX, DataY);


% 2. HD + FL
DataX = PGLSvariables.X(rows2); DataY = PGLSvariables.Y(rows2);
Data = [DataY DataX];
C = Vparent(rows2, rows2);

[rsq2, n2, slope2, SE2] =  RegGLS2(Data,[],[],C,0,0.05,1000);
[rsq2_OLS, n2_OLS, slope2_OLS, SE2_OLS] = OLSfit(DataX, DataY);


% 3. FL only
DataX = PGLSvariables.X(rows3); DataY = PGLSvariables.Y(rows3);
Data = [DataY DataX];
C = Vparent(rows3, rows3);

[rsq3, n3, slope3, SE3] =  RegGLS2(Data,[],[],C,0,0.05,1000);
[rsq3_OLS, n3_OLS, slope3_OLS, SE3_OLS] = OLSfit(DataX, DataY);



rTable = { 'Group', 'R^{2}', 'n', 'Slope', 'SE'; ...
           'All (HD+OI+FL)', rsq1, n1, slope1, SE1; ...
           'HD+FL', rsq2, n2, slope2, SE2; ...
           'FL only', rsq3, n3, slope3, SE3 };
disp(rTable);


ResultsTable = { ...
'Group',           'Model', 'R2',     'n',   'Slope',    'SE'; ...
'All classes',     'PGLS',  rsq1,     n1,    slope1,     SE1; ...
'All classes',     'OLS',   rsq1_OLS, n1_OLS, slope1_OLS, SE1_OLS; ...
'HD + FL',         'PGLS',  rsq2,     n2,    slope2,     SE2; ...
'HD + FL',         'OLS',   rsq2_OLS, n2_OLS, slope2_OLS, SE2_OLS; ...
'FL only',         'PGLS',  rsq3,     n3,    slope3,     SE3; ...
'FL only',         'OLS',   rsq3_OLS, n3_OLS, slope3_OLS, SE3_OLS ...
};

% Format all numeric entries to strings with 2 decimals
for i = 2:size(ResultsTable,1)      % skip header row
    for j = 3:size(ResultsTable,2)  % numeric columns
        if isnumeric(ResultsTable{i,j})
            ResultsTable{i,j} = sprintf('%.2f', ResultsTable{i,j});
        end
    end
end


disp(ResultsTable);











function [rsq, n, slope, SE] = OLSfit(X, Y)
    n = length(Y);
    Xmat = [ones(n,1) X];
    b = Xmat \ Y;          % [intercept; slope]
    slope = b(2);

    Yhat = Xmat * b;
    residuals = Y - Yhat;

    % R²
    rsq = 1 - sum(residuals.^2) / sum((Y - mean(Y)).^2);

    % SE of slope
    s2 = sum(residuals.^2) / (n - 2);
    SE = sqrt(s2 / sum((X - mean(X)).^2));
end




function [bestScale, bestDet] = findDetScaleToOne(A, scaleRange, nTests)
% findDetScaleToOne  Find a scalar to divide a matrix by so that det(A/scale) ? 1
%
%   bestScale = findDetScaleToOne(A)
%   bestScale = findDetScaleToOne(A, scaleRange)
%   bestScale = findDetScaleToOne(A, scaleRange, nTests)
%   [bestScale, bestDet] = findDetScaleToOne(A, ...)
%
%   - A          : square matrix
%   - scaleRange : [min max] range to search (default [1 3000])
%   - nTests     : number of test points in the range (default 100)
%
%   The function searches for scale in the given range that minimizes
%   |log(|det(A/scale)|)|, i.e., makes |det(A/scale)| as close to 1 as possible.

    if size(A,1) ~= size(A,2)
        error('Matrix A must be square.');
    end

    if nargin < 2 || isempty(scaleRange)
        scaleRange = [1 3000];
    end
    if nargin < 3 || isempty(nTests)
        nTests = 100;
    end

    scales = linspace(scaleRange(1), scaleRange(2), nTests);
    scores = zeros(size(scales));

    for k = 1:numel(scales)
        d = det(A / scales(k));               % scale by division
        scores(k) = abs(log(abs(d) + eps));   % closeness of |det| to 1
    end

    [~, idx] = min(scores);
    bestScale = scales(idx);
    if nargout > 1
        bestDet = det(A / bestScale);
    end
end











