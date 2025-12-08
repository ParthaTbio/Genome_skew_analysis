
% correlate Skew to fork speed.

%% === 1. Settings & load table ===
filePath = "E:\Partha\data\SkewAnalysis\ForkData.xlsx";
seqDir   = "E:\Partha\data\SkewAnalysis\ForkSequenceData";

T = readtable(filePath);

%% === Compute S once per unique (species, accession) combination ===
accStr = strtrim(string(T.accession));

% Keep only rows that have a non-empty accession (needed to locate FASTA)
hasAcc   = accStr ~= "";
T_hasAcc = T(hasAcc, :);
acc_has  = accStr(hasAcc);

% Group by unique (species, accession) pairs
[Gu, species_u_acc, acc_u] = findgroups(T_hasAcc.species, acc_has);

nU      = numel(species_u_acc);
S_unique = nan(nU,1);

for k = 1:nU
    spk  = species_u_acc{k}; 
    acck = acc_u(k);

    fastaFile = fullfile(seqDir, acck + ".fasta");

    if ~isfile(fastaFile)
        fprintf('Missing FASTA for %s', acck);
        continue
    end

    fr = fastaread(fastaFile);
    if iscell(fr), fr = fr{1}; end
    seq = upper(fr.Sequence);

    % --- Run OriFinder function ---
    Grouping = 'RY'; % Force RY grouping
        TaxId     = acck;
    seqFolder = seqDir;
    [Ori_shifted, Ori, Terminus, ~] = OriFinder(TaxId, seqFolder, Grouping);

    % --- Convert sequence to numeric vector ---
    num_vec = seq2num(seq, Grouping);   % entries are +1 or -1

    % Circularly shift sequence
    num_vec_shifted = circshift(num_vec, Terminus);

    % Split at Ori_shifted
    left_part  = num_vec_shifted(1:Ori_shifted);
    right_part = num_vec_shifted(Ori_shifted+1:end);

    % Define L and R as total non-zero entries
    L = sum(left_part  ~= 0);
    R = sum(right_part ~= 0);

    % Compute DL and DR based on excess counts
    % DL = excess of -1 over +1 on LEFT
    DL = sum(left_part == -1) - sum(left_part == +1);

    % DR = excess of +1 over -1 on RIGHT
    DR = sum(right_part == +1) - sum(right_part == -1);

    % Define S as ratio
    SL = DL./L;
    SR = DR./R;

    S_unique(k) = max([abs(SL), abs(SR)]);
end

% Map S back to all rows of T (including replicate speed entries)
Svals = nan(height(T),1);

for k = 1:nU
    mask_sameAcc = strcmp(T.species, species_u_acc{k}) & (accStr == acc_u(k));

    % Also assign S to rows with same species but missing accession (if any)
    mask_noAcc_sameSp = strcmp(T.species, species_u_acc{k}) & (accStr == "");

    Svals(mask_sameAcc | mask_noAcc_sameSp) = S_unique(k);
end

% Store Svals in table
T.S = Svals;

%% === Species-wise aggregation and errorbar plot ===
% Remove rows where S or speed is missing
valid   = ~isnan(T.S) & ~isnan(T.speed_kbpm);
T_valid = T(valid, :);

% Group by species
[G, species_u] = findgroups(T_valid.species);

% Species-wise S (take mean in case of duplicates)
S_species = splitapply(@mean, T_valid.S, G);

% Species-wise speed stats
mean_speed = splitapply(@mean,  T_valid.speed_kbpm, G);
std_speed  = splitapply(@std,   T_valid.speed_kbpm, G);
n_speed    = splitapply(@numel, T_valid.speed_kbpm, G);
sem_speed  = std_speed ./ sqrt(n_speed);   % standard error (optional)


%% Plot

figure;
hold on;
% --- Scatter with error bars ---
errorbar(S_species, mean_speed, sem_speed, 'o', ...
    'LineStyle', 'none', ...
    'MarkerFaceColor', [0 109 119] ./ 255, ...
    'MarkerEdgeColor', 'k');

xlabel('Skew (max(D/L))');
ylabel('Fork speed (kb/min)');
grid on;

% === Regression lines ===
x_all = S_species(:);
y_all = mean_speed(:);

% 1) Full dataset (black)
mdl_all = fitlm(x_all, y_all);
xfit = linspace(min(x_all), max(x_all), 100)';
yfit_all = predict(mdl_all, xfit);
plot(xfit, yfit_all, 'k-', 'LineWidth', 1.5);

% 2) Excluding outlier (teal)
mask = true(size(x_all));
mask(8) = false;                     % exclude the 8th point

x_sub = x_all(mask);
y_sub = y_all(mask);

mdl_sub = fitlm(x_sub, y_sub);
yfit_sub = predict(mdl_sub, xfit);
plot(xfit, yfit_sub, '-', 'LineWidth', 1, ...
    'Color', [0 109 119] ./ 255);

% Optional legend
legend({'Mean \pm SEM', 'OLS (all data)', 'OLS (excl. 8th point)'}, ...
       'Location', 'best', 'Box', 'off');

% === Species annotations ===
for ii = 1:numel(S_species)
    label_str = sprintf('%s (%d)', species_u{ii}, n_speed(ii));
    text(S_species(ii), mean_speed(ii), ['  ' label_str], ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 10, ...
        'Color', [0.5 0.5 0.5]);   % soft gray
end

% === Extract stats for table ===
n_all   = numel(x_all);
R2_all  = mdl_all.Rsquared.Ordinary;
p_all   = mdl_all.Coefficients.pValue(2);      % slope p-value
b_all   = mdl_all.Coefficients.Estimate(2);    % slope

n_sub   = numel(x_sub);
R2_sub  = mdl_sub.Rsquared.Ordinary;
p_sub   = mdl_sub.Coefficients.pValue(2);
b_sub   = mdl_sub.Coefficients.Estimate(2);

% === Build stats table strings ===
header = sprintf('Group              n    R^2     p-val      slope');

row1 = sprintf('All data          %2d   %.2f   %.2e     %.1f', ...
               n_all, R2_all, p_all, b_all);

row2 = sprintf('Excl. 8th pt      %2d   %.2f   %.2e     %.1f', ...
               n_sub, R2_sub, p_sub, b_sub);

tableLines = {header; row1; row2};

annotation('textbox', [0.45 0.55 0.1 0.1], ...
    'String', tableLines, ...
    'FontName', 'Courier New', ...
    'FontSize', 9, ...
    'EdgeColor', 'none', ...
    'BackgroundColor', 'none', ...
    'Interpreter', 'none', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'FitBoxToText', 'on');




hold off;




% ---- Log-log plot removed ----
% optional 






%% === Local function ===
function numericSeq = seq2num(seq, grouping)
    if isstring(seq), seq = char(seq); end
    switch upper(grouping)
        case 'RY'
            numericSeq = zeros(1, numel(seq));
            numericSeq(ismember(seq, ['A','G'])) = 1;
            numericSeq(ismember(seq, ['C','T'])) = -1;
        case 'MK'
            numericSeq = zeros(1, numel(seq));
            numericSeq(ismember(seq, ['T','G'])) = 1;
            numericSeq(ismember(seq, ['C','A'])) = -1;
        case 'GC'
            numericSeq = zeros(1, numel(seq));
            numericSeq(seq=='C') = -1;
            numericSeq(seq=='G') = +1;
        otherwise
            error('Unsupported grouping');
    end
end
