function [isMerged,isMergedIntoTwo,isBrokenIntoTwo,isTruncated,truncatedIdx,isShorten,...
    fusedMeanBspline,fusedCovBspline,...
    controlPointsMeanBsplineFused1,controlPointsCovBsplineFused1,...
    controlPointsMeanBsplineFused2,controlPointsCovBsplineFused2,...
    controlPointsMeanBsplineFused_secondPiece,controlPointsCovBsplineFused_secondPiece,...
    controlPointsMeanBsplineFused_truncated,controlPointsCovBsplineFused_truncated] = ...
    BsplineMergingCell(numControlPoints,numSamplePoints,stateDim,...
    observationMatrix,minimumLaneDist,...
    numControlPointsBspline1,numControlPointsBspline2,...
    controlPointsMeanBspline1,controlPointsMeanBspline2,...
    controlPointsCovBspline1,controlPointsCovBspline2)
% This function performs fusion of two B-spline trajectories with Gaussian
% distributed control points using pseudo measurements (obtained by interpolating Bspline1).  

controlPointsMeanBsplineFused1 = controlPointsMeanBspline1;
controlPointsMeanBsplineFused2 = controlPointsMeanBspline2;
controlPointsCovBsplineFused1 = controlPointsCovBspline1;
controlPointsCovBsplineFused2 = controlPointsCovBspline2;

% interpolate the first B-spline control point sequence (used as pseudo
% measurements) 
[interpolatedMeanBspline1,interpolatedCovBspline1] = ...
    BsplineInterpolation(numControlPoints,numSamplePoints,stateDim,observationMatrix,...
    numControlPointsBspline1,controlPointsMeanBspline1,controlPointsCovBspline1);

% interpolate the second B-spline control point sequence
[interpolatedMeanBspline2,interpolatedCovBspline2] = ...
    BsplineInterpolation(numControlPoints,numSamplePoints,stateDim,observationMatrix,...
    numControlPointsBspline2,controlPointsMeanBspline2,controlPointsCovBspline2);

numInterpolatedPoints1 = size(interpolatedMeanBspline1,2);
numInterpolatedPoints2 = size(interpolatedMeanBspline2,2);

idxMatrix = zeros(5,numInterpolatedPoints1);
% iterate through each pseudo measurement
for i = 1:numInterpolatedPoints1
    laneDists = inf(numInterpolatedPoints2,1);
    % compute the distance between this pseudo measurement and the
    % interpolated points on Bspline2
    for j = 1:numInterpolatedPoints2
        temp = interpolatedMeanBspline1(:,i)-interpolatedMeanBspline2(:,j);
        % The distance is determined by the maximum value of the 2D Euclidean
        % distance in the x-y plane and a scaled absolute distance of the z
        % plane. This is used to account for the fact that the position
        % estimate of the control points along the z-axis is less accurate.
        laneDists(j) = max([norm(temp(1:2)) abs(temp(3))/3*minimumLaneDist]);
    end
    % find the minimum distance
    [minDist,idx] = min(laneDists);
    % check if these two points are closely spaced
    if minDist < minimumLaneDist
        % indicator of whether there exists an interpolated point on
        % B-spline that is close to this pseudo measurement 
        idxMatrix(1,i) = 1; 
        % find parameter "u" that determined the measurement model of this
        % pseudo measurement -- check the document on B-spline fusion for
        % details
        idxMatrix(3,i) = rem(idx,numSamplePoints);
        % u is unnormalized, and its normalized value is in the range
        % (0,1]. The value "0" is excluded to avoid overcounting.
        if idxMatrix(3,i) == 0
            idxMatrix(3,i) = numSamplePoints;
        end
        % find parameter "i" that determined the subsequence of the control
        % point to be updated by this pseudo measurement -- check the
        % document on B-spline fusion for details.
        idxMatrix(2,i) = (idx-idxMatrix(3,i))/numSamplePoints+1;

        % find parameter "u" for the case the corresponding interpolated
        % point is instead used as a pseudo measurement.
        idxMatrix(5,i) = rem(i,numSamplePoints);
        if idxMatrix(5,i) == 0
            idxMatrix(5,i) = numSamplePoints;
        end
        % find parameter "i" for the case the corresponding interpolated
        % point is instead used as a pseudo measurement.
        idxMatrix(4,i) = (i-idxMatrix(5,i))/numSamplePoints+1;
    end
end

startIdx = find(idxMatrix(1,:),1);      % index of the first pseudo measurement
endIdx = find(idxMatrix(1,:),1,'last'); % index of the last pseudo measurement

% first check if there exists a B-spline control point sequence that needs
% to be divided into two parts
isTruncated = false;
truncatedIdx = 0;
controlPointsMeanBsplineFused_truncated = [];
controlPointsCovBsplineFused_truncated = [];
% check if there exists non-consecutive pairs of pseudo measurement
% (B-spline1) and interpolated points (B-spline2) that are in close
% distance
if ~isempty(startIdx) && any(idxMatrix(1,startIdx:endIdx) == 0)
    % find the index of the pseudo measurement corresponding to the last
    % pairs of pseudo measurement and interpolated point that are still in
    % close distance
    finalIdx = find(idxMatrix(1,startIdx+1:end)==0,1)+startIdx-1;
    % check if there exists sufficient number of pseudo measurement and
    % interpolated point pair of the two subsequences after dividing
    if finalIdx-startIdx+1 > numSamplePoints && endIdx-finalIdx+1 > numSamplePoints
        if numControlPointsBspline1 <= numControlPointsBspline2
            % the rule is to divide the B-spline with fewer control points
            truncatedIdx = 1;
            % find the control point index corresponding to the pseudo
            % measurement that is closest to the division point
            endControlPointIndex1 = idxMatrix(4,finalIdx);
            controlPointsMeanBsplineFused_truncated = controlPointsMeanBsplineFused1(:,endControlPointIndex1+1:end);
            controlPointsCovBsplineFused_truncated = controlPointsCovBsplineFused1(:,:,endControlPointIndex1+1:end);
            % check if the truncated B-spline control point sequence has
            % sufficient number of control points to be well defined
            if size(controlPointsMeanBsplineFused_truncated,2) >= numControlPoints
                isTruncated = true;
                controlPointsMeanBsplineFused1 = controlPointsMeanBsplineFused1(:,1:endControlPointIndex1+numControlPoints-1);
                controlPointsCovBsplineFused1 = controlPointsCovBsplineFused1(:,:,1:endControlPointIndex1+numControlPoints-1);
            end
        else
            truncatedIdx = 2;
            endControlPointIndex2 = idxMatrix(2,finalIdx);
            controlPointsMeanBsplineFused_truncated = controlPointsMeanBsplineFused2(:,endControlPointIndex2+1:end);
            controlPointsCovBsplineFused_truncated = controlPointsCovBsplineFused2(:,:,endControlPointIndex2+1:end);
            if size(controlPointsMeanBsplineFused_truncated,2) >= numControlPoints
                isTruncated = true;
                controlPointsMeanBsplineFused2 = controlPointsMeanBsplineFused2(:,1:endControlPointIndex2+numControlPoints-1);
                controlPointsCovBsplineFused2 = controlPointsCovBsplineFused2(:,:,1:endControlPointIndex2+numControlPoints-1);
            end
        end
    end
    endIdx = finalIdx;
end

% if found that one of the B-spline trajectory has been divided into two,
% directly return the resulting two B-spline trajectories.
if isTruncated
    isMerged = false;
    isMergedIntoTwo = false;
    isBrokenIntoTwo = false;
    isShorten = false;
    fusedMeanBspline = [];
    fusedCovBspline = [];
    controlPointsMeanBsplineFused2 = [];
    controlPointsCovBsplineFused2 = [];
    controlPointsMeanBsplineFused_secondPiece = [];
    controlPointsCovBsplineFused_secondPiece = [];
    return
end

% only perform fusion if there exists only one closed spaced segments and
% there exists sufficient number of pairs of pseudo measurement and
% interpolated point 
if ~isempty(startIdx) && ~any(idxMatrix(1,startIdx:endIdx) == 0) && endIdx-startIdx+1 >= numSamplePoints && ~isTruncated
    isMerged = true;
else
    isMerged = false;
    isMergedIntoTwo = false;
    isBrokenIntoTwo = false;
    isShorten = false;
    fusedMeanBspline = [];
    fusedCovBspline = [];
    controlPointsMeanBsplineFused1 = [];
    controlPointsCovBsplineFused1 = [];
    controlPointsMeanBsplineFused2 = [];
    controlPointsCovBsplineFused2 = [];
    controlPointsMeanBsplineFused_secondPiece = [];
    controlPointsCovBsplineFused_secondPiece = [];
    return
end

% indices of control points to be updated
controlPointIndex2 = idxMatrix(2,startIdx:endIdx);
uniqueControlPointIndex2 = unique(controlPointIndex2);
numUniqueControlPointIndex2 = length(uniqueControlPointIndex2);

% indices of control points to be updated if interpolated points from
% B-spline are instead treated as pseudo measurements
controlPointIndex1 = idxMatrix(4,startIdx:endIdx);
uniqueControlPointIndex1 = unique(controlPointIndex1);
numUniqueControlPointIndex1 = length(uniqueControlPointIndex1);

% iterate through the subsequence of control points to be updated
for j = 1:numUniqueControlPointIndex2
    % extract mean and covariance of concatenated control points
    predictedMean = controlPointsMeanBsplineFused2(:,uniqueControlPointIndex2(j):uniqueControlPointIndex2(j)+numControlPoints-1);
    predictedMean = reshape(predictedMean,numControlPoints*stateDim,1);
    predictedCov = zeros(stateDim*numControlPoints,stateDim*numControlPoints);
    for k = 1:numControlPoints
        predictedCov((k-1)*stateDim+1:k*stateDim,(k-1)*stateDim+1:k*stateDim) = ...
            controlPointsCovBsplineFused2(:,:,uniqueControlPointIndex2(j)+k-1)+1e-6*eye(stateDim);
    end

    % construct the information vector and matrix of concatenated control
    % points 
    Y = eye(stateDim*numControlPoints)/predictedCov;
    y = Y*predictedMean;

    % perform information update jointly for all the pseudo measurements
    % used to update this subsequence of control points
    idx = find(idxMatrix(2,1:endIdx)==uniqueControlPointIndex2(j));
    num_idx = length(idx);
    for i = idx(1):idx(end)
        currentObservationMatrix = observationMatrix(idxMatrix(3,i)/numSamplePoints,0);
        pseudoMeasMean = interpolatedMeanBspline1(:,i);
        pseudoMeasCov = interpolatedCovBspline1(:,:,i)+1e-6*eye(stateDim);
        inv_pseudoMeasCov = eye(stateDim)/pseudoMeasCov;
        I = currentObservationMatrix'*inv_pseudoMeasCov*currentObservationMatrix;
        iota = currentObservationMatrix'*inv_pseudoMeasCov*pseudoMeasMean;

        Y = Y+I/num_idx;
        y = y+iota/num_idx;
    end

    % convert back to the Gaussian form 
    updatedCovariance = eye(stateDim*numControlPoints)/Y;
    updatedMean = updatedCovariance*y;

    controlPointsMeanBsplineFused2(:,uniqueControlPointIndex2(j):uniqueControlPointIndex2(j)+numControlPoints-1) = reshape(updatedMean,stateDim,numControlPoints);
    for k = 1:numControlPoints
        % try
        controlPointsCovBsplineFused2(:,:,uniqueControlPointIndex2(j)+k-1) = ...
            updatedCovariance((k-1)*stateDim+1:k*stateDim,(k-1)*stateDim+1:k*stateDim);
        % catch
        %     uniqueControlPointIndex2
        % end

    end
end

% perform update but using interpolated points on B-spline2 as pseudo
% measurements
for j = 1:numUniqueControlPointIndex1
    predictedMean = controlPointsMeanBsplineFused1(:,uniqueControlPointIndex1(j):uniqueControlPointIndex1(j)+numControlPoints-1);
    predictedMean = reshape(predictedMean,numControlPoints*stateDim,1);
    predictedCov = zeros(stateDim*numControlPoints,stateDim*numControlPoints);
    for k = 1:numControlPoints
        predictedCov((k-1)*stateDim+1:k*stateDim,(k-1)*stateDim+1:k*stateDim) = ...
            controlPointsCovBsplineFused1(:,:,uniqueControlPointIndex1(j)+k-1)+1e-6*eye(stateDim);
    end
    Y = eye(stateDim*numControlPoints)/predictedCov;
    y = Y*predictedMean;
    idx = find(idxMatrix(4,1:endIdx)==uniqueControlPointIndex1(j));
    num_idx = length(idx);
    for i = idx(1):idx(end)
        currentObservationMatrix = observationMatrix(idxMatrix(5,i)/numSamplePoints,0);
        pseudoMeasMean = interpolatedMeanBspline2(:,(idxMatrix(2,i)-1)*numSamplePoints+idxMatrix(3,i));
        pseudoMeasCov = interpolatedCovBspline2(:,:,(idxMatrix(2,i)-1)*numSamplePoints+idxMatrix(3,i))+1e-6*eye(stateDim);
        inv_pseudoMeasCov = eye(stateDim)/pseudoMeasCov;
        I = currentObservationMatrix'*inv_pseudoMeasCov*currentObservationMatrix;
        iota = currentObservationMatrix'*inv_pseudoMeasCov*pseudoMeasMean;

        Y = Y+I/num_idx;
        y = y+iota/num_idx;
    end
    updatedCovariance = eye(stateDim*numControlPoints)/Y;
    updatedMean = updatedCovariance*y;
    controlPointsMeanBsplineFused1(:,uniqueControlPointIndex1(j):uniqueControlPointIndex1(j)+numControlPoints-1) = reshape(updatedMean,stateDim,numControlPoints);
    for k = 1:numControlPoints
        controlPointsCovBsplineFused1(:,:,uniqueControlPointIndex1(j)+k-1) = ...
            updatedCovariance((k-1)*stateDim+1:k*stateDim,(k-1)*stateDim+1:k*stateDim);
    end
end

isMergedIntoTwo = false;
isBrokenIntoTwo = false;
isShorten = false;
controlPointsMeanBsplineFused_secondPiece = [];
controlPointsCovBsplineFused_secondPiece = [];
if startIdx == 1 && endIdx == numInterpolatedPoints1
    % all the pseudo measurements from B-spline1 are used to update
    % B-spline2; in this case B-spline1 is fused into B-spline2
    fusedMeanBspline = controlPointsMeanBsplineFused2;
    fusedCovBspline = controlPointsCovBsplineFused2;
    isMergedIntoTwo = true;
elseif (idxMatrix(2,startIdx) == 1 && idxMatrix(3,startIdx) == 1 && ...
        idxMatrix(2,endIdx) == numControlPointsBspline2-numControlPoints+1 && idxMatrix(3,endIdx) == numSamplePoints)
    % this corresponds to the case that B-spline2 is closely spaced to part
    % of B-spline1; in this case B-spline2 is fused into B-spline1
    fusedMeanBspline = controlPointsMeanBsplineFused1;
    fusedCovBspline = controlPointsCovBsplineFused1;
    isMergedIntoTwo = true;
elseif startIdx == 1 && endIdx < numInterpolatedPoints1
    % the closely spaced segment includes part of B-spline1, starting from
    % its first control point
    if idxMatrix(2,endIdx) == numControlPointsBspline2-numControlPoints+1
        % this corresponds to the case that the closely spaced segment
        % includes the last control point of B-spline2; in this case the
        % fused B-spline is the concatenation of the updated B-spline2 and
        % later part of the updated B-spline 1 
        endControlPointIndex1 = idxMatrix(4,endIdx);
        fusedMeanBspline = [controlPointsMeanBsplineFused2 controlPointsMeanBsplineFused1(:,endControlPointIndex1+numControlPoints:end)];
        fusedCovBspline = cat(3,controlPointsCovBsplineFused2,controlPointsCovBsplineFused1(:,:,endControlPointIndex1+numControlPoints:end));
        isMergedIntoTwo = true;
    else
        % this corresponds to the case that the closely spaced segment
        % does not include the last control point of B-spline2; in this
        % case, there are still two B-splines after fusion, but one of them 
        % is shortened
        fusedMeanBspline = [];
        fusedCovBspline = [];
        endControlPointIndex1 = idxMatrix(4,endIdx);
        if numControlPointsBspline1-(endControlPointIndex1+1)+1 >= numControlPoints
            controlPointsMeanBsplineFused1 = controlPointsMeanBsplineFused1(:,endControlPointIndex1+1:end);
            controlPointsCovBsplineFused1 = controlPointsCovBsplineFused1(:,:,endControlPointIndex1+1:end);
            isShorten = true;
        end
    end
elseif startIdx > 1 && endIdx == numInterpolatedPoints1
    % the closely spaced segment includes part of B-spline1, (reversely)
    % starting from its last control point 
    if idxMatrix(2,startIdx) == 1
        % this corresponds to the case that the closely spaced segment
        % includes the first control point of B-spline2; in this case the
        % fused B-spline is the concatenation of the later part of the
        % updated B-spline 1 and the updated B-spline2 
        startControlPointIndex1 = idxMatrix(4,startIdx);
        fusedMeanBspline = [controlPointsMeanBsplineFused1(:,1:startControlPointIndex1-1) controlPointsMeanBsplineFused2];
        fusedCovBspline = cat(3,controlPointsCovBsplineFused1(:,:,1:startControlPointIndex1-1),controlPointsCovBsplineFused2);
        isMergedIntoTwo = true;
    else
        % this corresponds to the case that the closely spaced segment
        % does not include the first control point of B-spline2; in this
        % case, there are still two B-splines after fusion, but one of them 
        % is shortened
        fusedMeanBspline = [];
        fusedCovBspline = [];
        startControlPointIndex1 = idxMatrix(4,startIdx);
        if startControlPointIndex1+1 >= numControlPoints
            controlPointsMeanBsplineFused1 = controlPointsMeanBsplineFused1(:,1:startControlPointIndex1+1);
            controlPointsCovBsplineFused1 = controlPointsCovBsplineFused1(:,:,1:startControlPointIndex1+1);
            isShorten = true;
        end
    end
elseif startIdx > 1 && endIdx < numInterpolatedPoints1 && endIdx-startIdx+1 > numSamplePoints
    % this corresponds to the case that the closely spaced segment does not
    % include the two endpoints of B-spline1
    fusedMeanBspline = [];
    fusedCovBspline = [];
    if numControlPointsBspline1 <= numControlPointsBspline2
        % B-spline1 has fewer control points than B-spline2
        % index of first control point of B-spline1 of the closely spaced
        % segment
        endControlPointIndex1 = idxMatrix(4,endIdx);
        % index of last control point of B-spline1 of the closely spaced
        % segment
        startControlPointIndex1 = idxMatrix(4,startIdx);
        if endControlPointIndex1-startControlPointIndex1+1 > numControlPoints
            % check if the closely spaced segment covers sufficient number
            % of control points of B-spline1
            isBrokenIntoTwo = true;
            % check the second half of B-spline1 after truncation
            if numControlPointsBspline1-(endControlPointIndex1+1)+1 >= numControlPoints
                % B-spline1 has sufficient number of control points to be
                % divided into two parts
                controlPointsMeanBsplineFused_secondPiece = controlPointsMeanBsplineFused1(:,endControlPointIndex1+1:end);
                controlPointsCovBsplineFused_secondPiece = controlPointsCovBsplineFused1(:,:,endControlPointIndex1+1:end);
            else
                % if not, compensate for the missing control points, such
                % that the second piece of the truncated B-spline1 is
                % well-defined
                controlPointsMeanBsplineFused_secondPiece = controlPointsMeanBsplineFused1(:,end-numControlPoints+1:end);
                controlPointsCovBsplineFused_secondPiece = controlPointsCovBsplineFused1(:,:,end-numControlPoints+1:end);
            end
            % check the first half of B-spline1 after truncation
            if startControlPointIndex1+1 >= numControlPoints
                controlPointsMeanBsplineFused1 = controlPointsMeanBsplineFused1(:,1:startControlPointIndex1+1);
                controlPointsCovBsplineFused1 = controlPointsCovBsplineFused1(:,:,1:startControlPointIndex1+1);
            else
                controlPointsMeanBsplineFused1 = controlPointsMeanBsplineFused1(:,1:numControlPoints);
                controlPointsCovBsplineFused1 = controlPointsCovBsplineFused1(:,:,1:numControlPoints);
            end
        end
    else
        % B-spline1 has more control points than B-spline2; in this case
        % B-spline2 is divided into two parts instead
        endControlPointIndex2 = idxMatrix(2,endIdx);
        startControlPointIndex2 = idxMatrix(2,startIdx);
        if endControlPointIndex2-startControlPointIndex2+1 > numControlPoints
            isBrokenIntoTwo = true;
            if numControlPointsBspline2-(endControlPointIndex2+1)+1 >= numControlPoints
                controlPointsMeanBsplineFused_secondPiece = controlPointsMeanBsplineFused2(:,endControlPointIndex2+1:end);
                controlPointsCovBsplineFused_secondPiece = controlPointsCovBsplineFused2(:,:,endControlPointIndex2+1:end);
            else
                controlPointsMeanBsplineFused_secondPiece = controlPointsMeanBsplineFused2(:,end-numControlPoints+1:end);
                controlPointsCovBsplineFused_secondPiece = controlPointsCovBsplineFused2(:,:,end-numControlPoints+1:end);
            end
            if startControlPointIndex2+1 >= numControlPoints
                controlPointsMeanBsplineFused2 = controlPointsMeanBsplineFused2(:,1:startControlPointIndex2+1);
                controlPointsCovBsplineFused2 = controlPointsCovBsplineFused2(:,:,1:startControlPointIndex2+1);
            else
                controlPointsMeanBsplineFused2 = controlPointsMeanBsplineFused2(:,1:numControlPoints);
                controlPointsCovBsplineFused2 = controlPointsCovBsplineFused2(:,:,1:numControlPoints);
            end
        end
    end
else
    isMerged = false;
    fusedMeanBspline = [];
    fusedCovBspline = [];
end

end