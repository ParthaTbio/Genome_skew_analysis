function [nodeIdx, traitVals] = estimateAncestralTrait(tree, leafTrait)
% estimateAncestralTrait following:
% Revell, Liam J. "Ancestral state reconstruction of phenotypic characters." Evolutionary Biology (2025): 1-25.

%   function to estimate ancestral (internal node + root) trait
%   values given a phylogenetic tree and a continuous trait measured only
%   at the leaves.
%
%   INPUT:
%       tree      - MATLAB phylogenetic tree object (e.g. from phytreeread)
%       leafTrait - column or row vector of trait values for all leaves,
%                   in the order of get(tree, 'LeafNames').
%
%   OUTPUT:
%       nodeIdx   - column vector of node indices (1..NumLeaves+NumBranches)
%       traitVals - column vector of trait values for each node index.
%

% --- Basic tree info ---
numLeaves   = get(tree, 'NumLeaves');
pointers    = get(tree, 'Pointers');
numBranches = size(pointers, 1);
branchIdx = numLeaves + (1:numBranches);
totalNodes = numLeaves + numBranches;
nodeIdx    = (1:totalNodes).';

% --- Covariance matrix C_HO (branches vs leaves) ---
C_HO_parent = computeCovariance2(tree, 1:(numLeaves + numBranches));
C_HO = C_HO_parent(numLeaves+1:end, 1:numLeaves);

% --- Covariance matrix C (all nodes vs leaves) ---
% covariance matrix
C = computeCovariance2(tree, 1:numLeaves);

% --- Computing Weight---
I = eye(size(C, 2));
onesRow = ones(1, numLeaves);
onesCol = ones(numLeaves,1);

Cinv = C\eye(size(C, 2));

% Scalar term: (1' * Cinv * 1)^(-1)
alpha = 1 / (onesRow * Cinv * onesCol);

% Weight 
W = nan(numBranches, numLeaves);
% W = ( alpha*onesCol + C_HO * (I - Cinv * onesCol * onesRow * alpha) ) * Cinv;
for i = 1: size(W,1)
    C_iHO = C_HO(i,:);
    W(i,:) = ( alpha*onesRow + C_iHO * (I - Cinv * onesCol* onesRow * alpha) ) * Cinv;
end

% --- Output trait vector ---
traitVals = nan(totalNodes, 1);

% Set leaf trait values 
leafTrait = leafTrait(:); 
if numel(leafTrait) ~= numLeaves
    error('Number of leaf traits (%d) must match NumLeaves (%d).', ...
    numel(leafTrait), numLeaves);
end
traitVals(1:numLeaves) = leafTrait; % given trait data
branchTrait = W*leafTrait;          % computed trait data
traitVals(branchIdx) = branchTrait;

end
