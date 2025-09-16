function [Ori_shifted, Ori, Terminus, DisparityMax] = OriFinder(TaxId, seqFolder, Grouping, depth, fileType)
%%
% OriFinder scans the sequence and identifies the origin and terminus positions
% for a given Taxonomy Id based on nucleotide skew.
% Also returns the maximum disparity found.
%
% Usage:
%   [Ori_shifted, Ori, Terminus, DisparityMax] = OriFinder(TaxId, seqFolder, Grouping, depth, fileType)
%
% Inputs:
%   Tax Id    - Taxonomy ID (string or char)
%   seqFolder - Folder containing .mat or .fna sequence files. Ensure each file has name same as its Taxonomy Id
%   Grouping  - Grouping type, e.g., 'RY', 'MK', 'GC'
%   depth     - Depth of search (number of initial shifts to test)
%   fileType  - 'fna' (default) or 'mat'
%
% Outputs:
%   Ori_shifted  - Origin after applying best circular shift (So that the skew profile taks a 'V' shape)
%   Ori          - Original origin index before shift (Origin location on the given sequence without any circular shift)
%   Terminus     - True terminus on the original sequence (Shifted_index)
%   DisparityMax - Maximum cumulative skew difference found
%% 
    if nargin < 3
        Grouping = 'RY'; % Default Grouping 'RY'
    end
    if nargin < 4
        depth = 10; % default depth
    end
    if nargin < 5
        fileType = 'fna'; % default file type
    end

    % Ensure TaxId is character array
    TaxId = char(TaxId);

    % Load sequence depending on fileType
    switch lower(fileType)
        case 'mat'
            seqFile = fullfile(seqFolder, [TaxId '.mat']);
            if exist(seqFile, 'file') ~= 2
                error('MAT file for %s not found in %s', TaxId, seqFolder);
            end
            load(seqFile, 'seqData');

        case 'fna'
            seqFile = fullfile(seqFolder, [TaxId '.fna']);
            if exist(seqFile, 'file') ~= 2
                error('FNA file for %s not found in %s', TaxId, seqFolder);
            end
            % Read FASTA
            seqStruct = fastaread(seqFile);
            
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
            
        otherwise
            error('Unsupported fileType: %s. Use ''mat'' or ''fna''.', fileType);
    end

    % Convert to numeric sequence depending on grouping (RY, MK or GC)
    OrigNumSeq = seq2num(seqData, Grouping);
    seqLen = length(OrigNumSeq);

    % Generate initial shifts based on depth
    testShifts = round(linspace(0, seqLen-1, depth));

    bestDiff = -inf;
    DisparityMax = NaN;
    Terminus = NaN;
    Ori_shifted = NaN;

    % Try multiple initial shifts
    for initShift = testShifts
        numSeq = circshift(OrigNumSeq, initShift);
        netShift = initShift;

        cumSkew = cumsum(numSeq);
        maxDiff = max(cumSkew) - min(cumSkew);

        improved = true;
        while improved
            improved = false;

            % Step 1: shift min to start
            [~, minIdx] = min(cumSkew);
            shift1 = 2 - minIdx;
            numSeq = circshift(numSeq, shift1);
            netShift = mod(netShift + shift1, seqLen);

            % Step 2: shift max to end
            cumSkew = cumsum(numSeq);
            [~, maxIdx] = max(cumSkew);
            shift2 = seqLen - maxIdx;
            numSeq = circshift(numSeq, shift2);
            netShift = mod(netShift + shift2, seqLen);

            % Step 3: check improvement
            cumSkew = cumsum(numSeq);
            newDiff = max(cumSkew) - min(cumSkew);
            if newDiff > maxDiff
                maxDiff = newDiff;
                improved = true;
            end
        end

        % Keep track of the best run
        if maxDiff > bestDiff
            bestDiff = maxDiff;
            DisparityMax = maxDiff;
            Terminus = netShift;
            [~, Ori_shifted] = min(cumSkew);
        end
    end

    % Compute the original origin before shift
    Ori = mod(Ori_shifted - Terminus, seqLen);
    if Ori == 0
        Ori = seqLen;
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