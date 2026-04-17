function [interpolatedMeanBspline,interpolatedCovBspline] = ...
    BsplineInterpolation(numControlPoints,numSamplePoints,stateDim,observationMatrix,...
    numControlPointsBspline,controlPointsMeanBspline,controlPointsCovBspline)
% This function computes a sequnece of Gaussian distributed interpolated
% points of a B-spline control point sequence, where each control point is
% also Gaussian distributed.

interpolatedMeanBspline = zeros(stateDim,numSamplePoints*(numControlPointsBspline-(numControlPoints-1)));
interpolatedCovBspline = zeros(stateDim,stateDim,numSamplePoints*(numControlPointsBspline-(numControlPoints-1)));
for i = 1:numControlPointsBspline-(numControlPoints-1)
    controlPointsCovBsplineReshape = zeros(stateDim*numControlPoints,stateDim);
    for k = 1:numControlPoints
        controlPointsCovBsplineReshape((k-1)*stateDim+1:k*stateDim,:) = controlPointsCovBspline(:,:,i+k-1);
    end

    % The mean and covariance of the Gaussian distributed interpolated
    % point is given by the weighted sum of the means and covariances of
    % three control points.
    sampleMean = zeros(stateDim,numSamplePoints);
    sampleCov = zeros(stateDim,stateDim,numSamplePoints);
    for j = 1:numSamplePoints
        currentObservationMatrix = observationMatrix((j-1)/numSamplePoints,0);
        sampleMean(:,j) = currentObservationMatrix*reshape(controlPointsMeanBspline(:,i:numControlPoints+(i-1)),stateDim*numControlPoints,1);
        sampleCov(:,:,j) = currentObservationMatrix*controlPointsCovBsplineReshape;
    end

    interpolatedMeanBspline(:,(i-1)*(numSamplePoints)+1:i*(numSamplePoints)) = sampleMean;
    interpolatedCovBspline(:,:,(i-1)*(numSamplePoints)+1:i*(numSamplePoints)) = sampleCov;
end

end