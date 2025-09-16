%% Interactive plotting of shifted cumulative skew (overwrite figure)

% Plots the cumulative skew profile of the sequence data for those the
% origin and terminus are identified
% It also plots a vertical line at the location of identified origin
% This code can be used to visualize the skew profiles one by one to see
% the strength of skew and the accuracy of predicted origin and terminus

% Ensure that the sequence data (.fna) is stored in 'seqFolder' with file
% name same as the TaxId of the of the organism

%% File paths
seqFolder = 'E:\Partha\data\SkewAnalysis\genomes_archive'; % contains the sequence data
inputTableFile = "GrowthTime.xlsx";
sheetName = 'OriginData';  % contains the position of origin

%% Load table
T = readtable(inputTableFile, 'Sheet', sheetName);
T = T(~strcmp(T.Domain, 'Archaeon') , :);

%% Create figure once and overwrite the plot
hFig = figure('Name', 'Cumulative Skew', 'NumberTitle', 'off');

%% Loop over genomes
for i = 1:height(T)
    acc = strtrim(string(T.species_tax_id(i)));  % fixed brace indexing issue
    if acc == "" , continue; end

    % Proceed only if Classification is not empty
    if isempty(T.Classification{i}) || strlength(T.Classification{i}) == 0
        continue;
    end

    % Determine grouping from Classification column
    Grouping = T.Classification{i};

    fnaFile = fullfile(seqFolder, acc + '.fna');  % changed from .mat
    if exist(fnaFile, 'file') ~= 2
        warning('Sequence file not found for %s', acc);
        continue;
    end
    
    try
        % Load sequence from .fna
        seqStruct = fastaread(fnaFile);
        
        % Check if Chromosome I exists
        idxChrI = find(contains({seqStruct.Header}, 'Chromosome I', 'IgnoreCase', true), 1);
        
        if ~isempty(idxChrI)
            % Use Chromosome I
            seqData = seqStruct(idxChrI).Sequence;
        else
            % Otherwise, take the longest sequence
            [~, idxLongest] = max(cellfun(@length, {seqStruct.Sequence}));
            seqData = seqStruct(idxLongest).Sequence;
        end
        
        seqData = upper(seqData);
        
        numSeq = seq2num(seqData, Grouping);  % numeric conversion based on grouping

        % Shift sequence
        shiftVal = T.Terminus(i);  % using Terminus from mergedMax
        numSeq = circshift(numSeq, shiftVal);

        % Clear figure for this genome
        clf(hFig);

        % Plot cumulative sum
        cumSeq = cumsum(numSeq);
        plot(cumSeq, 'b', 'LineWidth', 1.5);
        hold on;

        % Draw vertical line at Ori_shifted
        oriX = T.Ori_shifted(i);
        yLimits = ylim;
        plot([oriX oriX], yLimits, 'r--', 'LineWidth', 1.5);

        title(['Cumulative ', Grouping, ' skew: ', acc]);
        xlabel('Position'); ylabel(['Cumulative ', Grouping, ' skew']);
        grid on;

    catch ME
        warning('Error processing %s: %s', acc, ME.message);
        continue;
    end

    % --- User input for next step ---
    userChoice = input('Move to next sequence? (Y/N): ', 's');
    if strcmpi(userChoice, 'N')
        disp('Exiting loop...');
        break;
    end
end






%% Sub-function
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
