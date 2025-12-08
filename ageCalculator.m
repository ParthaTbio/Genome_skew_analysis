function [ageMax, birthTime] = ageCalculator(tree, nodeIdx)
% nodeHeightFromRoot
%   Returns the height of a given node from the root (its "age"), and
%   the height of its parent from the root (its "birth time"), using the
%   sum of branch lengths along the path.
%
%   INPUT:
%       tree     - MATLAB phylogenetic tree object
%       nodeIdx  - Index of the node (leaf or internal)
%
%   OUTPUT:
%       ageMax    - Height of the node from root (sum of branch lengths)
%       birthTime - Height of the parent node from root (excluding the
%                   focal branch length). For the root node, birthTime is
%                   set to NaN.

    % --- Extract tree meta ---
    numLeaves   = get(tree, 'NumLeaves');
    pointers    = get(tree, 'Pointers');
    distances   = get(tree, 'Distances');
    numBranches = size(pointers,1);

    % --- Build parent map ---
    parentMap = containers.Map('KeyType','int32','ValueType','int32');
    for i = 1:numBranches
        parentNode = numLeaves + i;           % this internal node index
        for c = pointers(i,:)
            parentMap(int32(c)) = int32(parentNode);
        end
    end

    % --- Trace from node up to root ---
    path = nodeIdx;
    current = nodeIdx;
    while parentMap.isKey(current)
        current = parentMap(current);
        path = [path current];
    end

    % --- Height = sum of branch lengths on this path ---
    % Full height (age) of the node from root
    ageMax = sum(distances(path));

    % Height of the parent from root: exclude the focal branch length
    if numel(path) > 1
        parentPath = path(2:end);   % start from parent node
        birthTime  = sum(distances(parentPath));
    else
        % node is root; no parent
        birthTime = NaN;
    end
end




