% This script performs Bayesian B-spline fusion via pseudo measurement
% update

% clear; clc; dbstop if error;
function [results_merge_mat_path]=BsplineFusion_func(areaID, dataIDs, minimumLaneDist, flag_plot)
% loading stored multi-lane estimates in the form of sequence of B-spline
% control point sequences

mat_base_folder = 'Results';

% minimumLaneDist = 1.0;
num_control_points_for_shortest_bspline = 10;

results_merge_mat_path=sprintf("%s/area%d_B2F_map_results_oxts", mat_base_folder, areaID);


controlPointsSeqs = [];
for dataID = dataIDs
    results_opt_path = sprintf("%s_000%d.mat", results_merge_mat_path, dataID);
    
        fprintf('dataID: %s: \n', string(dataID))
        
        results_opt_mat = load(results_opt_path);
            
        valid_idx=true(1,length(results_opt_mat.controlPointsSmoothed));
        for iota = 1:length(results_opt_mat.controlPointsSmoothed)
            controlPoints = results_opt_mat.controlPointsSmoothed(iota);
            if ~isempty(controlPoints)
                %nbr_controlPoints=size(controlPoints.mean, 2);
                x_std = std(controlPoints.mean(1,:));
                y_std = std(controlPoints.mean(2,:));
                x_cov_std = std(controlPoints.cov(1,1,:));
                y_cov_std = std(controlPoints.cov(2,2,:));

                % if (x_std<1) && (y_std<1)
                %     valid_idx(iota)=false;
                % end
                if  (x_cov_std>0.5) ||  (y_cov_std>0.5)
                    %fprintf('dataID: %d, legID:%d, iota: %d, x_std: %f, y_std: %f, x_cov_std: %f, y_cov_std: %f \n',dataID, legID, iota, x_std, y_std, x_cov_std, y_cov_std)

                    % valid_idx(iota)=false;
    
                end

                fprintf('dataID: %d, iota: %d, x_std: %f, y_std: %f, x_cov_std: %f, y_cov_std: %f \n',dataID, iota, x_std, y_std, x_cov_std, y_cov_std)
            end
        end
        controlPointsSeqs = [controlPointsSeqs results_opt_mat.controlPointsSmoothed(find(valid_idx))];

    

end

% figure;hold on;
% axis equal
% grid on

%  filter out control points that have cov > 0.1 
numLane = length(controlPointsSeqs);
ii=1;
controlPointsSeqs_ = [];
for i = 1:numLane
     valid_idx_x = (controlPointsSeqs(i).cov(1,1,:)<0.1);
     valid_idx_y = (controlPointsSeqs(i).cov(2,2,:)<0.1);
     valid_idx = valid_idx_x & valid_idx_y;
     fprintf('i: %d, length(valid_idx_x): %d, sum(valid_idx): %d \n',i, length(valid_idx_x), sum(valid_idx))
     if length(valid_idx)>num_control_points_for_shortest_bspline
     
        controlPointsSeqs_ii.cov = controlPointsSeqs(i).cov(:,:,valid_idx);
        controlPointsSeqs_ii.mean = controlPointsSeqs(i).mean(:, valid_idx);
        
        % scatter(controlPointsSeqs_ii.mean(1,:),controlPointsSeqs_ii.mean(2,:));plot(controlPointsSeqs_ii.mean(1,:),controlPointsSeqs_ii.mean(2,:));text(controlPointsSeqs_ii.mean(1,1),controlPointsSeqs_ii.mean(2,1), int2str(i),"Color",'r');text(controlPointsSeqs_ii.mean(1,end),controlPointsSeqs_ii.mean(2,end), int2str(i), 'Color','k')

        controlPointsSeqs_ = [controlPointsSeqs_ controlPointsSeqs_ii];

        ii=ii+1;
     end
end
controlPointsSeqs = controlPointsSeqs_;




results_merge_mat_path = strcat(results_merge_mat_path, '_fused.mat');
numControlPoints = 3;
numSamplePoints = 10;
stateDim = 3;
measurementDim = 3;
basisFunctionMatrix = BsplineBasisMatrix(numControlPoints);
u_t_vec = @(t,tI) [1 (t-tI) (t-tI)^2]';
observationMatrix = @(t,tI) kron((basisFunctionMatrix*u_t_vec(t,tI))', eye(measurementDim));


numLane = length(controlPointsSeqs);
controlPointsSeqsCell = cell(numLane,1);
for i = 1:numLane
    controlPointsSeqsCell{i} = controlPointsSeqs(i);
end

% interpolate all the B-spline control point sequences and combine them
% into a single sequence
interpolatedPointsID = cell(numLane,1);
interpolatedPointsMean = cell(numLane,1);
interpolatedPointsCov = cell(numLane,1);

setOfPointsID = [];
setOfPointsMean = [];
setOfPointsCov = [];

for i = 1:numLane
    numControlPointsBspline = size(controlPointsSeqs(i).mean,2);
    [interpolatedPointsMean{i},interpolatedPointsCov{i}] = ...
        BsplineInterpolation(numControlPoints,numSamplePoints,stateDim,observationMatrix,...
        numControlPointsBspline,controlPointsSeqs(i).mean,controlPointsSeqs(i).cov);
    interpolatedPointsID{i} = i*ones(1,(numControlPointsBspline-numControlPoints+1)*numSamplePoints);

    setOfPointsID = [setOfPointsID interpolatedPointsID{i}];
    setOfPointsMean = [setOfPointsMean interpolatedPointsMean{i}];
    setOfPointsCov = cat(3,setOfPointsCov,interpolatedPointsCov{i});
end

% perform clustering for the means of the interpolated points
idx = dbscan(setOfPointsMean',1,1);
numGroups = length(unique(idx));

% put B-spline control point sequences with interpolated points fall into
% the same cluster into the same group
groupIDs = cell(numGroups,1);
for i = 1:numGroups
    groupIDs{i} = unique(setOfPointsID(idx==i));
end

groupIDs = mergeCellsWithCommonElements(groupIDs);
numGroups = length(groupIDs);

for i = 1:numGroups
    IDs = groupIDs{i};
    [~,idx] = sort(cellfun(@(x) size(x.mean,2),controlPointsSeqsCell(IDs)),'ascend');
    controlPointsSeqsCell(IDs) = controlPointsSeqsCell(IDs(idx));
    groupIDs{i} = sort(IDs(idx));
end

controlPointsSeqsCellBeforeMerge = controlPointsSeqsCell;

%% Illustrate B-splines before fusion
if flag_plot
numLane = length(controlPointsSeqsCellBeforeMerge);
interpolatedSmoothedLane = cell(numLane,1);
for iota = 1:numLane
    if ~isempty(controlPointsSeqsCellBeforeMerge{iota})
        controlPoints = controlPointsSeqsCellBeforeMerge{iota}.mean;

        interpolatedPoints = zeros(stateDim, numSamplePoints*(size(controlPoints,2)-(numControlPoints-1)));
        for ii = 1:size(controlPoints,2)-(numControlPoints-1)
            samplePoints = zeros(stateDim, numSamplePoints+1);
            for jj = 1:numSamplePoints+1
                samplePoints(:,jj) = observationMatrix((jj-1)/numSamplePoints,0)* ...
                    reshape(controlPoints(:,1+(ii-1):numControlPoints+(ii-1)),stateDim*numControlPoints,1);
            end
            interpolatedPoints(:,(ii-1)*(numSamplePoints+1)+1:ii*(numSamplePoints+1)) = samplePoints;
        end
        interpolatedSmoothedLane{iota} = interpolatedPoints;
    end
end

fig = figure('Color', [1 1 1]);
grid on
hold on

defaultPosition = get(fig, 'Position');
newWidth = defaultPosition(3)*2;
newHeight = defaultPosition(4)*2;
set(fig, 'Position', [defaultPosition(1), defaultPosition(2), newWidth, newHeight]);

for iota = 1:length(interpolatedSmoothedLane)
    interpolatedPoints = interpolatedSmoothedLane{iota};
    if ~isempty(interpolatedPoints)
        plot(interpolatedPoints(1,:),interpolatedPoints(2,:),'Color',[0 0.4470 0.7410],'LineWidth',2)
        text(interpolatedPoints(1,1),interpolatedPoints(2,1),int2str(iota))
    end
end

axis equal

xlabel('x (m)',Interpreter='latex')
ylabel('y (m)',Interpreter='latex')

set(gca, 'DefaultTextInterpreter', 'latex', 'TickLabelInterpreter', 'latex', 'FontSize', 20);
end

fprintf('minimumLaneDist: %f m\n', minimumLaneDist)
fprintf('num_control_points_for_shortest_bspline: %d \n', num_control_points_for_shortest_bspline)


%% Greedy fusion

fprintf('numGroups: %s\n', string(numGroups))
track_j = false;
% perform fusion for each group separately
for i = 1:numGroups
    fprintf('%d ',i)
    % obtain ID of B-splines in this group
    IDs = groupIDs{i};
    numID = length(IDs);
    % only perform fusion if there exists at least two B-splines in this
    % group
    if length(IDs) >= 2
        j = 1;
        while(1)
            % note that "numID" changes in the fusion process, so the
            % condition ".. > numID" needs to be put outside while(1)
            if j > numID
                break;
            end
            % sequentially check if two B-splines can be fused or not
            k = j+1;
            while(1)
                if k > numID
                    break;
                end
                isTruncated = false;
                isBrokenIntoTwo = false;
                if ~isempty(controlPointsSeqsCell{IDs(j)}) && ~isempty(controlPointsSeqsCell{IDs(k)})
                    if size(controlPointsSeqsCell{IDs(j)}.mean,2) > 0 && size(controlPointsSeqsCell{IDs(k)}.mean,2) > 0
                        [isMerged,isMergedIntoTwo,isBrokenIntoTwo,isTruncated,truncatedIdx,isShorten,...
                            fusedMeanBspline,fusedCovBspline,...
                            controlPointsMeanBsplineFused1,controlPointsCovBsplineFused1,...
                            controlPointsMeanBsplineFused2,controlPointsCovBsplineFused2,...
                            controlPointsMeanBsplineFused_secondPiece,controlPointsCovBsplineFused_secondPiece,...
                            controlPointsMeanBsplineFused_truncated,controlPointsCovBsplineFused_truncated] = ...
                            BsplineMergingCell(numControlPoints,numSamplePoints,stateDim,...
                            observationMatrix,minimumLaneDist,...
                            size(controlPointsSeqsCell{IDs(j)}.mean,2),size(controlPointsSeqsCell{IDs(k)}.mean,2),...
                            controlPointsSeqsCell{IDs(j)}.mean,controlPointsSeqsCell{IDs(k)}.mean,...
                            controlPointsSeqsCell{IDs(j)}.cov,controlPointsSeqsCell{IDs(k)}.cov);
                    else
                        isMerged = false;
                    end
                else
                    isMerged = false;
                end
                if isMerged
                    if isMergedIntoTwo
                        % in this case, two B-splines are merged into two
                        controlPointsSeqsCell{IDs(k)}.mean = fusedMeanBspline;
                        controlPointsSeqsCell{IDs(k)}.cov = fusedCovBspline;
                        controlPointsSeqsCell{IDs(j)}.mean = [];
                        controlPointsSeqsCell{IDs(j)}.cov = [];
                    else
                        % in this case, the number of B-splines remains the
                        % same after fusion
                        controlPointsSeqsCell{IDs(j)}.mean = controlPointsMeanBsplineFused1;
                        controlPointsSeqsCell{IDs(j)}.cov = controlPointsCovBsplineFused1;
                        controlPointsSeqsCell{IDs(k)}.mean = controlPointsMeanBsplineFused2;
                        controlPointsSeqsCell{IDs(k)}.cov = controlPointsCovBsplineFused2;
                        if isBrokenIntoTwo
                            % in this case, one more B-spline is added to
                            % the group after fusion
                            controlPointsSeqsCell{end+1,1}.mean = controlPointsMeanBsplineFused_secondPiece;
                            controlPointsSeqsCell{end,1}.cov = controlPointsCovBsplineFused_secondPiece;
                            IDs = [IDs length(controlPointsSeqsCell)];
                            numID = numID+1;
                        end
                    end
                end
                if isTruncated
                    % in this case, one of the B-spline is divided into two
                    % parts
                    if truncatedIdx == 1
                        controlPointsSeqsCell{IDs(j)}.mean = controlPointsMeanBsplineFused1;
                        controlPointsSeqsCell{IDs(j)}.cov = controlPointsCovBsplineFused1;
                    elseif truncatedIdx == 2
                        controlPointsSeqsCell{IDs(k)}.mean = controlPointsMeanBsplineFused2;
                        controlPointsSeqsCell{IDs(k)}.cov = controlPointsCovBsplineFused2;
                    end
                    controlPointsSeqsCell{end+1,1}.mean = controlPointsMeanBsplineFused_truncated;
                    controlPointsSeqsCell{end,1}.cov = controlPointsCovBsplineFused_truncated;
                    IDs = [IDs length(controlPointsSeqsCell)];
                    numID = numID+1;
                end
                % check if the fusion process is moved on to the next
                % B-spline or not. Note that a fused B-spline can still be
                % fused with other B-splines. Thus, "k" remains the same if
                % a new B-spline is "created" in the fusion process
                if ~isTruncated && ~isBrokenIntoTwo && ~isShorten
                    k = k+1;
                    track_j = true;
                else
                    track_j = false;
                end
            end
            if track_j
                j = j+1;
            end
        end
    end
    groupIDs{i} = IDs;
end

%% Illustrate B-splines after fusion

controlPointsSeqsCell = controlPointsSeqsCell(cellfun(@(x) ~isempty(x.mean),controlPointsSeqsCell));

if flag_plot
fig = figure('Color', [1 1 1]);
grid on
hold on

defaultPosition = get(fig, 'Position');
newWidth = defaultPosition(3)*2;
newHeight = defaultPosition(4)*2;
set(fig, 'Position', [defaultPosition(1), defaultPosition(2), newWidth, newHeight]);

axis equal

xlabel('x (m)',Interpreter='latex')
ylabel('y (m)',Interpreter='latex')

numLane = length(controlPointsSeqsCell);
interpolatedSmoothedLane = cell(numLane,1);
for iota = 1:numLane
    if ~isempty(controlPointsSeqsCell{iota})
        controlPoints = controlPointsSeqsCell{iota}.mean;

        interpolatedPoints = zeros(stateDim, numSamplePoints*(size(controlPoints,2)-(numControlPoints-1)));
        for ii = 1:size(controlPoints,2)-(numControlPoints-1)
            samplePoints = zeros(stateDim, numSamplePoints+1);
            for jj = 1:numSamplePoints+1
                samplePoints(:,jj) = observationMatrix((jj-1)/numSamplePoints,0)* ...
                    reshape(controlPoints(:,1+(ii-1):numControlPoints+(ii-1)),stateDim*numControlPoints,1);
            end
            interpolatedPoints(:,(ii-1)*(numSamplePoints+1)+1:ii*(numSamplePoints+1)) = samplePoints;
        end
        interpolatedSmoothedLane{iota} = interpolatedPoints;
    end
end

for iota = 1:length(interpolatedSmoothedLane)
    interpolatedPoints = interpolatedSmoothedLane{iota};
    if ~isempty(interpolatedPoints)
        plot(interpolatedPoints(1,:),interpolatedPoints(2,:),'LineWidth',2)
        text(interpolatedPoints(1,1),interpolatedPoints(2,1),int2str(iota))
    end
end

end
%% Post-processing

%  remove the ones with less than 5 control points from  controlPointsSeqsCell
% controlPointsSeqs_= [];
% for i=1:length(controlPointsSeqsCell)
%     x_std = std(controlPointsSeqsCell{i}.mean(1,:));
%     y_std = std(controlPointsSeqsCell{i}.mean(2,:));
%      fprintf('i: %d, x_std: %f, y_std: %f, size(controlPointsSeqsCell{i}.mean,2): %d \n',i, x_std, y_std, size(controlPointsSeqsCell{i}.mean,2))
% 
%     if size(controlPointsSeqsCell{i}.mean,2)>num_control_points_for_shortest_bspline && (x_std>5) && (y_std>5)
%         controlPointsSeqs_ = [controlPointsSeqs_ controlPointsSeqsCell{i}];
%     end
% end



minimumCurvature = 1/20;
controlPointSeqsPostProcessed = controlPointsSeqsCell;

u_t_vec_derivative = @(t,tI) [0 1 2*(t-tI)]';
velocityMatrix = @(t,tI) kron((basisFunctionMatrix*u_t_vec_derivative(t,tI))', eye(measurementDim));

accelerationMatrix = kron((basisFunctionMatrix*[0 0 2]')', eye(measurementDim));

numSamplePoints = 10;
numLane = length(controlPointSeqsPostProcessed);
minHeadTailLen = numControlPoints;
for i = 1:numLane
    numTimeSteps = size(controlPointSeqsPostProcessed{i}.mean,2);

    controlPointSeqsPostProcessed{i}.mean = [controlPointSeqsPostProcessed{i}.mean(:,1) controlPointSeqsPostProcessed{i}.mean controlPointSeqsPostProcessed{i}.mean(:,end)];
    controlPointSeqsPostProcessed{i}.cov = cat(3,controlPointSeqsPostProcessed{i}.cov(:,:,1),controlPointSeqsPostProcessed{i}.cov);
    controlPointSeqsPostProcessed{i}.cov = cat(3,controlPointSeqsPostProcessed{i}.cov,controlPointSeqsPostProcessed{i}.cov(:,:,end));

    validTimeSteps = true(numTimeSteps,1);
    for j = 1:minHeadTailLen
        
            controlPoints = reshape(controlPointSeqsPostProcessed{i}.mean(:,j:j+numControlPoints-1),stateDim*numControlPoints,1);
        
            
        
        sampleVel = zeros(stateDim, numSamplePoints+1);
        sampleAcc = zeros(stateDim, numSamplePoints+1);
        sampleCurvature = zeros(numSamplePoints+1,1);
        for k = 1:numSamplePoints+1
            sampleVel(:,k) = velocityMatrix((k-1)/numSamplePoints,0)*controlPoints;
            sampleAcc(:,k) = accelerationMatrix*controlPoints;
            sampleCurvature(k) = norm(cross(sampleVel(:,k), sampleAcc(:,k)))/norm(sampleVel(:,k))^3;
        end
        if any(sampleCurvature > minimumCurvature)
            validTimeSteps(j) = false;
        end
    end
    for j = numTimeSteps-(minHeadTailLen-1):numTimeSteps
        
            controlPoints = reshape(controlPointSeqsPostProcessed{i}.mean(:,j:j+numControlPoints-1),stateDim*numControlPoints,1);
        
            
        
            sampleVel = zeros(stateDim, numSamplePoints+1);
        sampleAcc = zeros(stateDim, numSamplePoints+1);
        sampleCurvature = zeros(numSamplePoints+1,1);
        for k = 1:numSamplePoints+1
            sampleVel(:,k) = velocityMatrix((k-1)/numSamplePoints,0)*controlPoints;
            sampleAcc(:,k) = accelerationMatrix*controlPoints;
            sampleCurvature(k) = norm(cross(sampleVel(:,k), sampleAcc(:,k)))/norm(sampleVel(:,k))^3;
        end
        if any(sampleCurvature > minimumCurvature)
            validTimeSteps(j) = false;
        end
    end

    controlPointSeqsPostProcessed{i}.mean = controlPointsSeqsCell{i}.mean(:,validTimeSteps);
    controlPointSeqsPostProcessed{i}.cov = controlPointsSeqsCell{i}.cov(:,:,validTimeSteps);
end

numControlPointsPerLane = cellfun(@(x) size(x.mean,2),controlPointSeqsPostProcessed);
controlPointSeqsPostProcessed = controlPointSeqsPostProcessed(numControlPointsPerLane>numControlPoints);

numLane = length(controlPointSeqsPostProcessed);
interpolatedSmoothedLane = cell(numLane,1);
for iota = 1:numLane
    if ~isempty(controlPointSeqsPostProcessed{iota})
        controlPoints = controlPointSeqsPostProcessed{iota}.mean;

        interpolatedPoints = zeros(stateDim, numSamplePoints*(size(controlPoints,2)-(numControlPoints-1)));
        for ii = 1:size(controlPoints,2)-(numControlPoints-1)
            samplePoints = zeros(stateDim, numSamplePoints+1);
            for jj = 1:numSamplePoints+1
                samplePoints(:,jj) = observationMatrix((jj-1)/numSamplePoints,0)* ...
                    reshape(controlPoints(:,1+(ii-1):numControlPoints+(ii-1)),stateDim*numControlPoints,1);
            end
            interpolatedPoints(:,(ii-1)*(numSamplePoints+1)+1:ii*(numSamplePoints+1)) = samplePoints;
        end
        interpolatedSmoothedLane{iota} = interpolatedPoints;
    end
end

if flag_plot
fig = figure('Color', [1 1 1]);
grid on
hold on

defaultPosition = get(fig, 'Position');
newWidth = defaultPosition(3)*2;
newHeight = defaultPosition(4)*2;
set(fig, 'Position', [defaultPosition(1), defaultPosition(2), newWidth, newHeight]);

axis equal

xlabel('x (m)',Interpreter='latex')
ylabel('y (m)',Interpreter='latex')

for iota = 1:length(interpolatedSmoothedLane)
    interpolatedPoints = interpolatedSmoothedLane{iota};
    if ~isempty(interpolatedPoints)
        plot(interpolatedPoints(1,:),interpolatedPoints(2,:),'k','LineWidth',2)
        text(interpolatedPoints(1,1),interpolatedPoints(2,1),int2str(iota))
    end
end

set(gca, 'DefaultTextInterpreter', 'latex', 'TickLabelInterpreter', 'latex', 'FontSize', 14);
end
fprintf('\n')
fprintf('saved results data in: %s\n', results_merge_mat_path)
save(results_merge_mat_path,'interpolatedSmoothedLane', 'controlPointSeqsPostProcessed','controlPointsSeqsCell');


end