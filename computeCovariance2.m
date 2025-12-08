function [V, leafNames] = computeCovariance2(tree, idxInTree)
% computeCovarianceFromTree
%   Compute covariance matrix (V) from a phylogenetic tree.
%
%   INPUT:
%       nwkTree    - matlab phytree
%       idxInTree  - Vector of node indices (leaves and/or internal
%                    branches). If empty or not provided, defaults to
%                    1:NumLeaves (all leaves only).
%
%   OUTPUT:
%       leafNames  - Names of the leaves in the tree (all leaves,
%                   independent of idxInTree)
%       V          - Covariance matrix (distance from root to MRCA)
%                    for the nodes specified in idxInTree.


% --- Extract tree info ---
leafNames = get(tree, 'LeafNames');
numLeaves = get(tree, 'NumLeaves');

% If no node indices are provided, default to all leaves.
if nargin < 2 || isempty(idxInTree)
    idxInTree = 1:numLeaves;
end

pointers = get(tree, 'Pointers');
allDists = get(tree, 'Distances');
%     allDists(:) =1; % discrete branch lengths

numBranches = size(pointers,1);

% --- Build child ? parent map ---
parentMap = containers.Map('KeyType','int32','ValueType','int32');
for i = 1:numBranches
    parentNode = numLeaves + i;  % index of this internal node
    for c = pointers(i, :)
        parentMap(int32(c)) = int32(parentNode);
    end
end

% --- Precompute ancestor paths for requested nodes ---
idxInTree = idxInTree(:)';          % row vector
n = numel(idxInTree);
paths = cell(n,1);
for k = 1:n
    nodeIdx = idxInTree(k);
    paths{k} = tracePathToRoot(nodeIdx, parentMap);
end

% --- Compute covariance matrix V ---
V = zeros(n,n);
for i = 1:n
    pathi = paths{i};
    for j = i:n
        pathj = paths{j};
        mrcaIdx = findMRCA(pathi, pathj);
        pos = find(pathi == mrcaIdx, 1, 'first');
        pathFromMrcaToRoot = pathi(pos:end);
        
        distToRoot = sum(allDists(pathFromMrcaToRoot));
        % distToRoot = length(allDists(pathFromMrcaToRoot)); % For discrete branch lengths (just count edges):
        
        V(i,j) = distToRoot;
        V(j,i) = distToRoot;
    end
end

end

%% --- Helper functions ---
function path = tracePathToRoot(node, parentMap)
path = node;
current = node;
while parentMap.isKey(current)
    current = parentMap(current);
    path = [path, current];
end
end

function mrca = findMRCA(path1, path2)
common = intersect(path1, path2, 'stable');
mrca = common(1);
end


