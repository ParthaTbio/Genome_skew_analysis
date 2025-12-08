%% Load both sheets from the Excel file
filePath = "E:\Partha\data\SkewAnalysis\GrowthTime.xlsx";

T_disparity = readtable(filePath, 'Sheet', 'Disparity');
T_data      = readtable(filePath, 'Sheet', 'Data');

%% Merge on species_tax_id (keeps only common IDs)
T = innerjoin(T_disparity, T_data, 'Keys', 'species_tax_id');

%% Filter out Archaeon under column 'Domain'
T = T(~strcmpi(T.Domain, 'Archaeon'), :);

%% Remove rows with missing 'L' value
T = rmmissing(T, 'DataVariables', {'L'});

%% === 2. Compute log10 values ===
T.log_doubling_h = log10(T.doubling_h);
T.log_Length = log10(T.genome_size);
T.log_maxLR = log10(max([T.L, T.R], [], 2));

%% === 3. Assign Lifestyle (vectorized) ===
T.Obligate_intracellular = string(T.Obligate_intracellular);
T.Free_living = string(T.Free_living);

Lifestyle = repmat("Host_dependency", height(T), 1);
Lifestyle(strcmpi(strtrim(T.Obligate_intracellular), "Yes")) = "Obligate_intracellular";
Lifestyle(strcmpi(strtrim(T.Free_living), "Yes")) = "Free_living";
T.Lifestyle = Lifestyle;

%% === 4. Define color maps ===
colorMap = containers.Map;
colorMap('Obligate_intracellular') = [226 149 120] ./ 255;
colorMap('Free_living') = [0 109 119] ./ 255;
colorMap('Host_dependency') = [131 197 190] ./ 255;

%% === Helper function to get stats ===
getStats = @(x,y) deal(corr(x,y,'Type','Pearson'), length(x), coefTest(fitlm(x,y)));

%% === 6. Linear regressions and scatter plot: Genome size vs Doubling time ===
figure; hold on; grid on;

% Scatter all points as filled bubbles (circles), colored by lifestyle
cats = categories(categorical(T.Lifestyle));
for i = 1:numel(cats)
    rows = strcmp(T.Lifestyle, cats{i});
    scatter(T.log_Length(rows), T.log_doubling_h(rows), 40, 'filled', ...
        'MarkerFaceColor', colorMap(cats{i}), 'MarkerEdgeColor', 'none');
end

% 1. All classes (HD+OI+FL)
rows1 = ismember(T.Lifestyle, {'Host_dependency','Obligate_intracellular','Free_living'});
mdl1 = fitlm(T.log_Length(rows1), T.log_doubling_h(rows1));
coeffs1 = mdl1.Coefficients.Estimate;
xfit = linspace(min(T.log_Length), max(T.log_Length), 100);
yfit1 = coeffs1(1) + coeffs1(2) * xfit;
plot(xfit, yfit1, 'k', 'LineWidth', 2);
[r1,n1,p1] = getStats(T.log_Length(rows1), T.log_doubling_h(rows1));

% 2. HD + FL
rows2 = ismember(T.Lifestyle, {'Host_dependency','Free_living'});
mdl2 = fitlm(T.log_Length(rows2), T.log_doubling_h(rows2));
coeffs2 = mdl2.Coefficients.Estimate;
yfit2 = coeffs2(1) + coeffs2(2) * xfit;
plot(xfit, yfit2, 'Color', [0.5 0.5 0.5], 'LineWidth', 2);
[r2,n2,p2] = getStats(T.log_Length(rows2), T.log_doubling_h(rows2));

% 3. FL only  
rows3 = strcmp(T.Lifestyle,'Free_living');
mdl3 = fitlm(T.log_Length(rows3), T.log_doubling_h(rows3));
coeffs3 = mdl3.Coefficients.Estimate;
yfit3 = coeffs3(1) + coeffs3(2) * xfit;
plot(xfit, yfit3, 'Color', colorMap('Free_living'), 'LineWidth', 2);
[r3,n3,p3] = getStats(T.log_Length(rows3), T.log_doubling_h(rows3));

xlabel('log_{10}(Genome size (in bp))','FontName','Times New Roman','FontSize',12);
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


header = sprintf('Group           n     R^{2}    p-val     slope ±CI');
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

%% === 7. Repeat for maxLR vs Doubling time ===
figure; hold on; grid on;
for i = 1:numel(cats)
    rows = strcmp(T.Lifestyle, cats{i});
    scatter(T.log_maxLR(rows), T.log_doubling_h(rows), 40, 'filled', ...
        'MarkerFaceColor', colorMap(cats{i}), 'MarkerEdgeColor', 'none');
end

% 1. All classes
mdl1 = fitlm(T.log_maxLR(rows1), T.log_doubling_h(rows1));
coeffs1 = mdl1.Coefficients.Estimate;
xfit = linspace(min(T.log_maxLR), max(T.log_maxLR), 100);
yfit1 = coeffs1(1) + coeffs1(2) * xfit;
plot(xfit, yfit1, 'k', 'LineWidth', 2);
[r1,n1,p1] = getStats(T.log_maxLR(rows1), T.log_doubling_h(rows1));

% 2. HD + FL
mdl2 = fitlm(T.log_maxLR(rows2), T.log_doubling_h(rows2));
coeffs2 = mdl2.Coefficients.Estimate;
yfit2 = coeffs2(1) + coeffs2(2) * xfit;
plot(xfit, yfit2, 'Color', [0.5 0.5 0.5], 'LineWidth', 2);
[r2,n2,p2] = getStats(T.log_maxLR(rows2), T.log_doubling_h(rows2));

% 3. FL only
mdl3 = fitlm(T.log_maxLR(rows3), T.log_doubling_h(rows3));
coeffs3 = mdl3.Coefficients.Estimate;
yfit3 = coeffs3(1) + coeffs3(2) * xfit;
plot(xfit, yfit3, 'Color', colorMap('Free_living'), 'LineWidth', 2);
[r3,n3,p3] = getStats(T.log_maxLR(rows3), T.log_doubling_h(rows3));

xlabel('log_{10}(Longest replichore length (in bp))','FontName','Times New Roman','FontSize',12);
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