%% 
% This script analyzes potential confounding factors influencing the observed correlation


%% Excel file
filePath = "E:\Partha\data\SkewAnalysis\GrowthTime.xlsx";

% Define the confounding factor
ConFact = 'gc_content';

% Sheets containing the data
T_disparity = readtable(filePath, 'Sheet', 'Disparity');
T_data      = readtable(filePath, 'Sheet', 'Data');
T_MetaData  = readtable(filePath, 'Sheet', 'MetaData');

% Merge all three tables on species_tax_id, keeping the confounding factor column
T = innerjoin(innerjoin(T_disparity, T_data, 'Keys', 'species_tax_id'), T_MetaData(:, {'species_tax_id', ConFact}), 'Keys', 'species_tax_id');

% Remove rows with empty or 'NA' confounding factor entries, and convert to numeric
T(strcmpi(strtrim(T.(ConFact)), 'NA') | strlength(strtrim(T.(ConFact))) == 0, :) = [];
T.(ConFact) = str2double(T.(ConFact));

% Filter out Archaeon under column 'Domain'
T = T(~strcmpi(T.Domain, 'Archaeon'), :);

% Remove rows with missing sequence or digin data
T = rmmissing(T, 'DataVariables', {'L'});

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

%% === 5. Define variables for analysis ===
x = T.log_metric2;
y = T.log_doubling_h;
z = T.(ConFact);

ind_all = ismember(T.Lifestyle, {'Host_dependency','Obligate_intracellular','Free_living'});
ind_free = strcmp(T.Lifestyle,'Free_living');

%% === 6. Correlation and Partial Correlation Analysis ===
% For both datasets (all and free-living)

for grp = { {'ind_all', ind_all, 'All Data'}, {'ind_free', ind_free, 'Free Living'} }
    idx = grp{1}{2};
    label = grp{1}{3};

    % Subset data
    x_sub = x(idx);
    y_sub = y(idx);
    z_sub = z(idx);

    % Simple correlation
    [R, P] = corr(x_sub, y_sub, 'rows', 'complete');

    % Partial correlation controlling for z
    [Rp, Pp] = partialcorr(x_sub, y_sub, z_sub, 'rows', 'complete');

    % Scatter plot with z as color scale
    figure('Name', label);
    scatter(x_sub, y_sub, 40, z_sub, 'filled');
    colormap('parula');
    colorbar;
    xlabel('log_{10}(max(replichore length/skew))');
    ylabel('log_{10}(Doubling Time (hr))');
    title(sprintf('%s: Correlation vs Partial Correlation (Confounded by %s)', label, ConFact));
    set(gca, 'FontSize', 12, 'LineWidth', 1.2);

    % Add formatted table with R² and p-values (R in fixed, p in scientific)
    R2  = R^2;
    R2p = Rp^2;

    headerStr = sprintf('Type           | R^2       | p-value\n');
    headerLine = repmat('-', 1, 40);
    dataStr = sprintf('%-15s | %-8.4f | %-8.3e\n', 'Correlation',   R2,  P);
    dataStr = [dataStr sprintf('%-15s | %-8.4f | %-8.3e\n', 'Partial Corr', R2p, Pp)];

    tableStr = sprintf('%s%s\n\n%s', headerStr, headerLine, dataStr);

    t = annotation('textbox', [0.22, 0.68, 0.3, 0.22], 'String', tableStr, ...
        'FitBoxToText', 'on', 'FontSize', 10, 'FontName', 'Consolas', ...
        'BackgroundColor', 'none', 'EdgeColor', 'none', 'Interpreter', 'none');
end
