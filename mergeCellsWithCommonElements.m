function outputCell = mergeCellsWithCommonElements(inputCell)
    % Initialize the graph
    numCells = length(inputCell);
    G = graph();

    % Add nodes to the graph
    for i = 1:numCells
        G = addnode(G, 1);
    end

    % Add edges between nodes with common elements
    for i = 1:numCells-1
        for j = i+1:numCells
            if ~isempty(intersect(inputCell{i}, inputCell{j}))
                G = addedge(G, i, j);
            end
        end
    end

    % Find connected components in the graph
    bins = conncomp(G);

    % Initialize output cell array
    outputCell = cell(1, max(bins));

    % Merge sets based on connected components
    for i = 1:max(bins)
        indices = bins == i;
        mergedSet = unique([inputCell{indices}]);
        outputCell{i} = mergedSet;
    end
end