%% GrowthTime_grouped_correlation.m 
% code for grouping by a confounding factor and
% performing per-group correlations between log_metric2 and log_doubling_h.

%% === 0. File and settings ===
filePath = "E:\Partha\data\SkewAnalysis\GrowthTime.xlsx";

% Define the confounding factor (keep as string in the MetaData sheet)
ConFact = 'range_salinity';

%% === 1. Read sheets ===
T_disparity = readtable(filePath, 'Sheet', 'Disparity');
T_data      = readtable(filePath, 'Sheet', 'Data');
T_MetaData  = readtable(filePath, 'Sheet', 'MetaData');

%% === 2. Merge tables on species_tax_id and keep the confounding factor column ===
% Keep the confounding factor as-is (string/cellstr) from MetaData
T = innerjoin(innerjoin(T_disparity, T_data, 'Keys', 'species_tax_id'), ...
    T_MetaData(:, {'species_tax_id', ConFact}), 'Keys', 'species_tax_id');

%% === 2.1 Clean confounding factor entries ===
cf_vals = string(T.(ConFact));
cf_trim = strtrim(cf_vals);
na_mask = (cf_trim == "" | lower(cf_trim) == "na");
T(na_mask, :) = [];

%% === 2.2 Filter out ===
T = T(~strcmpi(T.Domain, 'Archaeon'), :);
T = rmmissing(T, 'DataVariables', {'L'});

%% === 3. Compute metrics ===
T.log_doubling_h = log10(T.doubling_h);

% Slopes of left and right replichore (SL and SR)
T.SL = T.DL ./ T.L;
T.SR = T.DR ./ T.R;

% Metric 2: max(L./SL, R./SR) = max(replichore length/skew)
T.metric2 = max([T.L ./ T.SL, T.R ./ T.SR], [], 2);
T.log_metric2 = log10(T.metric2);

%% === 4. Define variables for analysis ===
x = T.log_metric2;
y = T.log_doubling_h;
% Keep confounding factor as provided (now ensured to be string)
z = string(T.(ConFact));

%% === 5. Group by confounding factor, merge small groups into 'Others', and perform correlation analysis ===
minCount = 10; % threshold for small groups

% First pass: get group counts
[orig_groups, ~, orig_group_idx] = unique(z, 'stable');
orig_counts = accumarray(orig_group_idx, 1);

% Identify small groups to merge
small_mask = orig_counts < minCount;
small_groups = orig_groups(small_mask);

% Merge small groups into 'Others'
if ~isempty(small_groups)
    for sg = 1:numel(small_groups)
        z(z == small_groups(sg)) = "Others";
    end
end

% Recompute groups after merging
[unique_groups, ~, group_idx] = unique(z, 'stable');
num_groups = numel(unique_groups);

% Assign colors for groups (Others forced to gray)
colors = lines(num_groups); % default MATLAB colors
others_idx = find(unique_groups == "Others");
if ~isempty(others_idx)
    colors(others_idx, :) = [0.6 0.6 0.6]; % gray
end

% Count per group (after merging)
group_counts = accumarray(group_idx, 1, [num_groups, 1]);

% Initialize correlation results
n_values = zeros(num_groups, 1);
r2_values = nan(num_groups, 1);
p_values = nan(num_groups, 1);

% Perform correlation analysis for each group (including Others)
for i = 1:num_groups
    n_values(i) = group_counts(i);
    group_mask = (group_idx == i);
    group_x = x(group_mask);
    group_y = y(group_mask);

    valid_mask = ~isnan(group_x) & ~isnan(group_y);
    group_x_valid = group_x(valid_mask);
    group_y_valid = group_y(valid_mask);

    if numel(group_x_valid) >= 2
        [corr_coeff, p_val] = corr(group_x_valid, group_y_valid);
        r2_values(i) = corr_coeff^2;
        p_values(i) = p_val;
    else
        r2_values(i) = NaN;
        p_values(i) = NaN;
    end
end

% Format r2 to 4 decimals and p-value to scientific notation
r2_str = arrayfun(@(v) sprintf('%.4f', v), r2_values, 'UniformOutput', false);
p_str  = arrayfun(@(v) sprintf('%.1e', v), p_values, 'UniformOutput', false);

% Create summary table without redundant group_counts column
group_summary = table(unique_groups, n_values, r2_str, p_str, ...
    'VariableNames', {'Group', 'n', 'r2', 'p_value'});

%% === 6. Scatter plot colored by group ===
figure; hold on;
% Plot and collect handles so we can customize legend order without changing internal indices
h = gobjects(num_groups,1);
for i = 1:num_groups
    mask = (group_idx == i);
    h(i) = scatter(x(mask), y(mask), 36, colors(i,:), 'filled');
end
xlabel('log_{10}(max(replichore length/skew))');
ylabel('log_{10}(doubling time (hr))');
title('Grouped Scatter Plot by Confounding Factor');

% Determine display order: keep original order but force 'Others' to last if present
others_idx = find(unique_groups == "Others");
if isempty(others_idx)
    display_order = 1:num_groups;
else
    display_order = [setdiff(1:num_groups, others_idx, 'stable'), others_idx];
end

% Create legend using handles in the desired display order
legend(h(display_order), unique_groups(display_order), 'Location', 'bestoutside');

% === 7. Annotate summary table on the figure ===

% Build formatted table string
header = sprintf('%-20s %-5s %-8s %-10s','Group','n','r2','p-val');

% Determine display_order same as used for legend (Others last)
others_idx = find(unique_groups == "Others");
if isempty(others_idx)
    display_order = 1:num_groups;
else
    display_order = [setdiff(1:num_groups, others_idx, 'stable'), others_idx];
end

rows = strings(num_groups,1);
for ii = 1:num_groups
    i = display_order(ii);
    rows(ii) = sprintf('%-20s %-5d %-8s %-10s', unique_groups(i), n_values(i), r2_str{i}, p_str{i});
end

% Join lines safely into a single character vector for annotation
rows_cell = cellstr(rows);
all_lines = [{header}; rows_cell];
annot_str = sprintf('%s\n', all_lines{:});

% Add annotation textbox (transparent background)
annotation('textbox',[0.15 0.15 0.3 0.7], 'String', annot_str, ...
    'FitBoxToText','on', 'BackgroundColor','none', 'EdgeColor','none', ...
    'FontName','Courier', 'FontSize',8);

hold off;
