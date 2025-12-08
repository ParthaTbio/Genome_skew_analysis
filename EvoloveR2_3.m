%% Excel file
filePath = "E:\Partha\data\SkewAnalysis\GrowthTime.xlsx";
nwkFile = "E:\Partha\data\SkewAnalysis\GrowthTime.nwk";

%% === 1. Read sheets ===
T_disparity = readtable(filePath, 'Sheet', 'Disparity');
T_data      = readtable(filePath, 'Sheet', 'Data');
T_MetaData  = readtable(filePath, 'Sheet', 'MetaData');

%% === 2. Merge tables on species_tax_id and keep the species column ===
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

% Metric 2: max(L./SL, R./SR) = max(replichore length/skew)
T.metric2 = max([T.L ./ T.SL, T.R ./ T.SR], [], 2);
T.log_metric2 = log10(T.metric2);

% --- Read tree ---
tree = phytreeread(nwkFile);

% remove species with zero branch length to avoid covariance matrix singularity
% allDists(50, 51, 69, 70 ) = 0  so either of the sisters are removed
tree = prune(tree, [50,70]);  % manually removed species
leafNames = get(tree, 'LeafNames');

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


% Leaf-level traits
predictorTraitData = T.log_metric2;
responseTraitData = T.log_doubling_h;


leafNames = get(tree, 'LeafNames');
numLeaves = get(tree, 'NumLeaves');

% Ancestral State Reconstruction using the article-
% Revell, Liam J. "Ancestral state reconstruction of phenotypic characters." Evolutionary Biology (2025): 1-25.
[~, AllPredictorTraitVals] = estimateAncestralTrait(tree, predictorTraitData);
[nodeIdx, AllResponseTraitVals] = estimateAncestralTrait(tree, responseTraitData);

% Calculate Age
Births = nan(size(nodeIdx)); Deaths = nan(size(nodeIdx));
for i = 1: size(nodeIdx,1)
    [Deaths(i), Births(i)] = ageCalculator(tree, i);
end



%% === Preallocate storage for video frames ===
Times = linspace(1e3, max(Deaths), 50);
X_store = cell(length(Times), 1);   % store X values at each time
Y_store = cell(length(Times), 1);   % store Y values at each time
T_store = Times(:);                 % store time points (column vector)

r2_vals = zeros (size(Times));
p_vals = zeros(size(Times));
nLineages = zeros(size(Times));

%% === Final iteration (Time = max Deaths) ===
X = AllPredictorTraitVals(1:numLeaves);
Y = AllResponseTraitVals(1:numLeaves);

[r, p] = corr(X, Y);

X_store{end} = X;
Y_store{end} = Y;
r2_vals(end) = r^2;
p_vals(end)  = p;
nLineages(end) = numLeaves;

%% === Iterate through remaining time points ===
for i = 1:length(Times)-1
    Time = Times(i);

    mask = (Deaths > Time) & (Births < Time);
    idx  = find(mask);

    X = AllPredictorTraitVals(idx);
    Y = AllResponseTraitVals(idx);

    % Store values
    X_store{i} = X;
    Y_store{i} = Y;

    % Compute correlation
    [r, p] = corr(X, Y);

    r2_vals(i) = r^2;
    p_vals(i)  = p;
    nLineages(i) = numel(X);
end


%% Plot results
figure('Units','normalized','Position',[0.1 0.1 0.6 0.6]);

primaryColor   = [0 109 119] ./ 255;
secondaryColor = [226 149 120] ./ 255;

TimeBackward  = max(Deaths) - Times;

%% === r^2 plot ===
subplot(2,1,1);
plot(TimeBackward, r2_vals, '-o', 'LineWidth', 1, 'MarkerSize',3, 'Color', primaryColor);
set(gca, 'XDir', 'reverse');  % flip x-axis

% Right axis
yyaxis right;
ylabel('R^{2} (existing lineages)');
ax = gca;
ax.YColor = primaryColor;    % customize right-axis color
ax.XColor = 'k';

grid on;

%% === p-value plot + number of groups ===
subplot(2,1,2);

% --- Left axis: number of groups ---
yyaxis left
plot(TimeBackward, nLineages, '-s', 'LineWidth', 1, 'MarkerSize', 4, 'Color', secondaryColor);
ylabel('Number existing lineages');
ax = gca;
ax.YColor = secondaryColor;  % left axis color
set(gca, 'XDir', 'reverse');

% --- Right axis: p-values (log scale) ---
yyaxis right
semilogy(TimeBackward, p_vals, '-o', 'LineWidth', 1, 'MarkerSize', 3, 'Color', primaryColor);
ylabel('p-value');
ax = gca;
ax.YColor = primaryColor;    % right axis color

xlabel('Time (MYA)');
grid on;




%% === Animated scatter plot: X vs Y over Time (save as MP4) ===

% Safety: compute global axis limits (ignore empty cells)
allX = cell2mat(X_store(~cellfun(@isempty, X_store)));
allY = cell2mat(Y_store(~cellfun(@isempty, Y_store)));

xPad = 0.05 * range(allX);
yPad = 0.05 * range(allY);

xlims = [min(allX) - xPad, max(allX) + xPad];
ylims = [min(allY) - yPad, max(allY) + yPad];

% Prepare figure
fig = figure('Color','w', 'Units','normalized', 'Position',[0.2 0.2 0.45 0.6]);

% Prepare video writer
videoPath = 'E:\Temp\TimeEvolutionScatter.mp4';
v = VideoWriter(videoPath, 'MPEG-4');
v.FrameRate = 1;   % frames per second (adjust as you like)
open(v);

for i = 1:length(Times)
    Xi = X_store{i};
    Yi = Y_store{i};

    clf(fig); 

    if ~isempty(Xi)
        scatter(Xi, Yi, 36, primaryColor, 'filled'); 
        hold on;

        % Regression line (only if enough points)
        if numel(Xi) >= 2
            pFit = polyfit(Xi, Yi, 1);
            xfit = linspace(xlims(1), xlims(2), 100);
            yfit = polyval(pFit, xfit);
            plot(xfit, yfit, 'LineWidth', 1.5, 'Color', secondaryColor);
        end
    else
        % If no data at this time, just show empty axes
        plot(nan, nan);
        hold on;
    end

    xlim(xlims);
    ylim(ylims);
    grid on;
    box on;
    
    xlabel('log_{10}(Skew-normalized replichore length (in bp))', ...
        'FontSize', 14, 'FontName', 'Times New Roman');
    
    ylabel('log_{10}(Bacterial doubling time (in hr))', ...
        'FontSize', 14, 'FontName', 'Times New Roman');
    
    
    txt = sprintf(['Time (in MYA) = %.1f\nn = %d\nR^2 = %.3f\np-val = %.2e'], ...
        TimeBackward(i), nLineages(i), r2_vals(i), p_vals(i));
    
    xText = xlims(1) + 0.02 * range(xlims);
    yText = ylims(2) - 0.05 * range(ylims);
    text(xText, yText, txt, ...
        'FontSize', 14, ...
        'VerticalAlignment', 'top', ...
        'FontName', 'Times New Roman');

    % Capture frame and write to video
    frame = getframe(fig);
    writeVideo(v, frame);
end

close(v);
disp(['Video saved to: ' videoPath]);














