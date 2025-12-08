%% Excel file
filePath = "E:\Partha\data\SkewAnalysis\GrowthTime.xlsx";

% Sheets containing the data
T_disparity = readtable(filePath, 'Sheet', 'Disparity');
T_data      = readtable(filePath, 'Sheet', 'Data');

% Merge on species_tax_id (keeps only common IDs)
T = innerjoin(T_disparity, T_data, 'Keys', 'species_tax_id');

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
% T.metric1 = T.L +T.R;  % longest chromosome length (model-II)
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

%% === Helper function to get stats ===
getStats = @(x,y) deal(corr(x,y,'Type','Pearson'), length(x), coefTest(fitlm(x,y)));

%% === 6. Linear regressions and scatter plot: max(Skew) vs Doubling time ===
figure; hold on; grid on;
cats = categories(categorical(T.Lifestyle));
for i = 1:numel(cats)
    rows = strcmp(T.Lifestyle, cats{i});
    scatter(T.log_metric1(rows), T.log_doubling_h(rows), 40, 'filled', ...
        'MarkerFaceColor', colorMap(cats{i}), 'MarkerEdgeColor', 'none');
end

rows1 = ismember(T.Lifestyle, {'Host_dependency','Obligate_intracellular','Free_living'});
rows2 = ismember(T.Lifestyle, {'Host_dependency','Free_living'});
rows3 = strcmp(T.Lifestyle,'Free_living');

% % % Cook's Distances show
% [nD1, r2D1, pD1] = TempCooksD(T.log_metric2(rows1), T.log_doubling_h(rows1))
% [nD2, r2D2, pD2] = TempCooksD(T.log_metric2(rows2), T.log_doubling_h(rows2))
% [nD3, r2D3, pD3] = TempCooksD(T.log_metric2(rows3), T.log_doubling_h(rows3))

% 1. All
mdl1 = fitlm(T.log_metric1(rows1), T.log_doubling_h(rows1));
coeffs1 = mdl1.Coefficients.Estimate;
xfit = linspace(min(T.log_metric1), max(T.log_metric1), 100);
yfit1 = coeffs1(1) + coeffs1(2) * xfit;
plot(xfit, yfit1, 'k', 'LineWidth', 2);
[r1,n1,p1] = getStats(T.log_metric1(rows1), T.log_doubling_h(rows1));

% 2. HD+FL
mdl2 = fitlm(T.log_metric1(rows2), T.log_doubling_h(rows2));
coeffs2 = mdl2.Coefficients.Estimate;
yfit2 = coeffs2(1) + coeffs2(2) * xfit;
plot(xfit, yfit2, 'Color', [0.5 0.5 0.5], 'LineWidth', 2);
[r2,n2,p2] = getStats(T.log_metric1(rows2), T.log_doubling_h(rows2));

% 3. FL only
mdl3 = fitlm(T.log_metric1(rows3), T.log_doubling_h(rows3));
coeffs3 = mdl3.Coefficients.Estimate;
yfit3 = coeffs3(1) + coeffs3(2) * xfit;
plot(xfit, yfit3, 'Color', colorMap('Free_living'), 'LineWidth', 2);
[r3,n3,p3] = getStats(T.log_metric1(rows3), T.log_doubling_h(rows3));

xlabel('log_{10}(max(Skew))','FontName','Times New Roman','FontSize',12);
ylabel('log_{10}(Doubling time (in hr))','FontName','Times New Roman','FontSize',12);
legend(cats, 'Location','best');

% Add formatted stats table
R2_1 =  r1^2;
R2_2 =  r2^2;
R2_3 =  r3^2;

ci1 = coefCI(mdl1); slopeCI1 = ci1(2,:);
ci2 = coefCI(mdl2); slopeCI2 = ci2(2,:);
ci3 = coefCI(mdl3); slopeCI3 = ci3(2,:);

row1_ci = slopeCI1(2) - coeffs1(2);
row2_ci = slopeCI2(2) - coeffs2(2);
row3_ci = slopeCI3(2) - coeffs3(2);


header = sprintf('Group           n     R^2    p-val     slope ±CI');
sep    = '-------------------------------------------------';
row1 = sprintf('All (HD+OI+FL)  %3d   %.2f   %.1e   %.2f ±%.2f', n1, R2_1, p1, coeffs1(2), row1_ci);
row2 = sprintf('HD+FL           %3d   %.2f   %.1e   %.2f ±%.2f', n2, R2_2, p2, coeffs2(2), row2_ci);
row3 = sprintf('FL only         %3d   %.2f   %.1e   %.2f ±%.2f', n3, R2_3, p3, coeffs3(2), row3_ci);

tableLines = {header; sep; row1; row2; row3};

annotation('textbox', [0.25 0.15 0.35 0.2], ...
    'String', tableLines, ...
    'FontName', 'Courier New', ...
    'FontSize', 9, ...
    'EdgeColor', 'none', ...
    'BackgroundColor', 'none', ...
    'Interpreter', 'tex', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FitBoxToText', 'on',...
    'VerticalAlignment', 'top', ...
    'FitBoxToText', 'on');

%% === 7. Linear regressions and scatter plot: max(replichore length/skew) vs Doubling time ===
figure; hold on; grid on;
for i = 1:numel(cats)
    rows = strcmp(T.Lifestyle, cats{i});
    scatter(T.log_metric2(rows), T.log_doubling_h(rows), 40, 'filled', ...
        'MarkerFaceColor', colorMap(cats{i}), 'MarkerEdgeColor', 'none');
end

% 1. All
mdl1 = fitlm(T.log_metric2(rows1), T.log_doubling_h(rows1));
coeffs1 = mdl1.Coefficients.Estimate;
xfit = linspace(min(T.log_metric2), max(T.log_metric2), 100);
yfit1 = coeffs1(1) + coeffs1(2) * xfit;
plot(xfit, yfit1, 'k', 'LineWidth', 2);
[r1,n1,p1] = getStats(T.log_metric2(rows1), T.log_doubling_h(rows1));

% 2. HD+FL
mdl2 = fitlm(T.log_metric2(rows2), T.log_doubling_h(rows2));
coeffs2 = mdl2.Coefficients.Estimate;
yfit2 = coeffs2(1) + coeffs2(2) * xfit;
plot(xfit, yfit2, 'Color', [0.5 0.5 0.5], 'LineWidth', 2);
[r2,n2,p2] = getStats(T.log_metric2(rows2), T.log_doubling_h(rows2));

% 3. FL only
mdl3 = fitlm(T.log_metric2(rows3), T.log_doubling_h(rows3));
coeffs3 = mdl3.Coefficients.Estimate;
yfit3 = coeffs3(1) + coeffs3(2) * xfit;
plot(xfit, yfit3, 'Color', colorMap('Free_living'), 'LineWidth', 2);
[r3,n3,p3] = getStats(T.log_metric2(rows3), T.log_doubling_h(rows3));

xlabel('log_{10}(max(replichore length/skew) (in bp))','FontName','Times New Roman','FontSize',12);
ylabel('log_{10}(Doubling time (in hr))','FontName','Times New Roman','FontSize',12);
legend(cats, 'Location','best');

% Add formatted stats table
R2_1 =  r1^2;
R2_2 =  r2^2;
R2_3 =  r3^2;

ci1 = coefCI(mdl1); slopeCI1 = ci1(2,:);
ci2 = coefCI(mdl2); slopeCI2 = ci2(2,:);
ci3 = coefCI(mdl3); slopeCI3 = ci3(2,:);

row1_ci = slopeCI1(2) - coeffs1(2);
row2_ci = slopeCI2(2) - coeffs2(2);
row3_ci = slopeCI3(2) - coeffs3(2);


header = sprintf('Group           n     R^2    p-val     slope ±CI');
sep    = '-------------------------------------------------';
row1 = sprintf('All (HD+OI+FL)  %3d   %.2f   %.1e   %.2f ±%.2f', n1, R2_1, p1, coeffs1(2), row1_ci);
row2 = sprintf('HD+FL           %3d   %.2f   %.1e   %.2f ±%.2f', n2, R2_2, p2, coeffs2(2), row2_ci);
row3 = sprintf('FL only         %3d   %.2f   %.1e   %.2f ±%.2f', n3, R2_3, p3, coeffs3(2), row3_ci);

tableLines = {header; sep; row1; row2; row3};

annotation('textbox', [0.25 0.15 0.35 0.2], ...
    'String', tableLines, ...
    'FontName', 'Courier New', ...
    'FontSize', 9, ...
    'EdgeColor', 'none', ...
    'BackgroundColor', 'none', ...
    'Interpreter', 'tex', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FitBoxToText', 'on',...
    'VerticalAlignment', 'top', ...
    'FitBoxToText', 'on');
