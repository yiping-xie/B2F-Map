function [controlPointsSmoothed,interpolatedLane,trueVehiclePoseWGS,interpolatedLaneWGS]=multiExtendedLaneTracking_from_data_func(pose_data, detections_in_ego, flag_plot)
% This script performs multiple lane line tracking using the extended
% object trajectory Poisson multi-Bernoulli filter using blocked Gibbs
% sampling, using given ego pose
% see https://ieeexplore.ieee.org/abstract/document/10224190 for details.


%clear; clc; dbstop if error; rng default

% input dataformat:
% pose_data.yaw_interpolated: (N,1)
% pose_data.speed_interpolated: (N,1), m/s
% pose_data.eastNorthUp_interpolated: (3,N)
% pose_data.egoPose: (4,4,N)
% pose_data.ROI_center: (3,1), lat, lon, 0

% length(detections): N
% size(detections{i}): 8xM; detections{timeStep}: x_enu, y_enu, z_enu, cluster_id, single/double line, type, color, std

% By default, we've set detection_range_x_max=16 (detection_range_x_min=0): for the
% lane marking detections input, we only use the lane markings up to 16 m
% (x-axis) in front of the vehicle
detection_range_x_max = 16; % m

roadSegmentOrientSeq = pose_data.yaw_interpolated;
assert (sum(isnan(roadSegmentOrientSeq)) == 0)

% ego vehicle pose in SE3
egoPose = pose_data.egoPose;

% total number of time steps
totalTimeStep = length(detections_in_ego);

detections = cell(totalTimeStep,1);
    for timeStep = 1:totalTimeStep
            clusters = detections_in_ego{timeStep};
            if size(clusters,2)>0
                clusters(1:3,:) = egoPose(1:3,1:3,timeStep)*clusters(1:3,:)+egoPose(1:3,4,timeStep);  
            end
            detections{timeStep} = [detections{timeStep} clusters];
    end
    

ROI_center = pose_data.ROI_center;



%% parameters

numControlPoints = 3;
basisFunctionMatrix = BsplineBasisMatrix(numControlPoints);

stateDim = 3;
% probability that the lane line does not terminate per time step
parameters.survivalProbability = 0.9995;
% probability that the lane line is split into two per time step
parameters.spawningProb = 2e-4;

parameters.transitionMatrix = ...
    [zeros(stateDim)  eye(stateDim)   zeros(stateDim);
    zeros(stateDim)  zeros(stateDim) eye(stateDim);
    zeros(stateDim)  -eye(stateDim)  2*eye(stateDim)];

% one new control point is appended every 5 time steps conditioned on
% existence
predInterval = 5;
samplingFreq = 15;
parameters.timeVector = 0:1/samplingFreq:totalTimeStep/samplingFreq;

timeInterval = predInterval/samplingFreq;
parameters.timeInterval = timeInterval;
parameters.motionNoiseCovariance = parameters.timeInterval*blkdiag(0.01*eye(stateDim),0.01*eye(stateDim),0.16*eye(stateDim));

% measurement model for B-spline
measurementDim = 3;
u_t_vec = @(t,tI) [1 (t-tI)/timeInterval ((t-tI)/timeInterval)^2]';
parameters.observationMatrix = @(t,tI) kron((basisFunctionMatrix*u_t_vec(t,tI))', eye(measurementDim));

% Gaussian approximation of uniformly distributed lane marking detection
% points; slightly increased uncertainty for newly detected lane marking
parameters.objectExtent = diag([3 0.05 0]).^2;
parameters.newObjectExtent = diag([3 0.25 0]).^2;

% the number of lane marking detection points per lane marking is Poisson
% distributed; this parameter is also jointly estimated in Bayesian
% filtering. The conjugate prior for Poisson likelihood is Gamma
% distribution.
parameters.PoissonObjectRateMean = 10;
parameters.PoissonObjectRateCov = 100;
parameters.gammaObjectRate = parameters.PoissonObjectRateMean/parameters.PoissonObjectRateCov;
parameters.gammaObjectShape = parameters.PoissonObjectRateMean*parameters.gammaObjectRate;
effectiveObjectWindowSize = 2;
parameters.gammaObjectEta = 1/(1-1/effectiveObjectWindowSize);

% Poisson clutter intensity
parameters.PoissonClutterIntensity = 1e-5;

% threshold for extracting lane line estimates from Bernoulli components
parameters.objectDetectionThreshold = 0.999;

% threshold for pruning Bernoulli components with small existence
% probability
parameters.pruneThreshold = 1e-4;

% threshold for terminating B-spline trajectory with small probability of
% being alive conditioned on existence
parameters.aliveThreshold = 1e-6;

% number of Gibbs sampling iterations
parameters.numGibbsIterations = 2e2;
% number of burn-in samples
parameters.burnInIterations = 1e2;

% whether to perform explicit sampling of trajectory existence; more
% efficient to not sample
parameters.enableObjectExistenceSampling = false;

% Poisson birth model
PoissonBirth.weight = 1e-4;
PoissonBirth.alpha = parameters.gammaObjectShape;
PoissonBirth.beta = parameters.gammaObjectRate;

% model-based initialization
% assuming Lanemarking.detection_range_x_min = 0
model_based_init_x = detection_range_x_max/2 -1;

startTimeStep = 1;

fprintf('startTimeStep: %s\n', string(startTimeStep))
fprintf('totalTimeStep: %s\n', string(totalTimeStep))
%% EOT

PoissonUndetected = PoissonBirth;
trackOrientedBernoulli = struct([]);

fprintf('\n')

for timeStep = startTimeStep:totalTimeStep
    fprintf('%d ',timeStep)
        Z = detections{timeStep};
        if ~isempty(Z)
            [~,idx] = sort(Z(4,:),'ascend');
            Z = Z(:,idx);
        end
    
        numDetections = size(Z,2);
        Z = [Z;1:numDetections]; % x_enu, y_enu, z_enu, cluster_id, single/double line, type, color, std, detection_idx
    measurementTime = parameters.timeVector(timeStep+1);

    % assume that the road orientation matches the vehicle's orientation
    % when the vehicle roughly moves to the position of the part of the
    % lane markings that are detected at the current time step
    vehiclePose = egoPose(:,:,timeStep);
    vehicleYaw = extractYaw(vehiclePose);
    Rz_yaw = [cos(vehicleYaw) -sin(vehicleYaw) 0; sin(vehicleYaw) cos(vehicleYaw) 0; 0 0 1];
    rotationMatrixYX = Rz_yaw'*vehiclePose(1:3,1:3);

    %currentSpeed = norm(Odometry.inputVector(1:2,timeStep));
    currentSpeed = pose_data.speed_interpolated(timeStep)/samplingFreq;
    timeStepAhead = floor(10/currentSpeed);

    roadYaw = roadSegmentOrientSeq(min(timeStep+timeStepAhead,totalTimeStep));
    rotationZ = [cos(roadYaw) -sin(roadYaw) 0; sin(roadYaw) cos(roadYaw) 0; 0 0 1];
    rotationMatrix = rotationZ*rotationMatrixYX;

    % construct the measurement model for each Bernoulli component
    numBernoulli = length(trackOrientedBernoulli);
    observationMatrixStack_k = zeros(measurementDim,stateDim*numControlPoints,numBernoulli);
    for i = 1:numBernoulli
        t_k = trackOrientedBernoulli(i).startTime+(trackOrientedBernoulli(i).numControlPoints-numControlPoints)*parameters.timeInterval;
        observationMatrixStack_k(:,:,i) = parameters.observationMatrix(measurementTime,t_k);
    end

    measLik = zeros(numDetections,numBernoulli+1);
    % compute the measurement likelihood for each lane marking center
    % detection point and (alive) Bernoulli component
    for i = 1:numBernoulli
        if trackOrientedBernoulli(i).isAlive
            
            measLik(:,i) = trackOrientedBernoulli(i).existence*trackOrientedBernoulli(i).endTimeProb(timeStep)*trackOrientedBernoulli(i).alpha/trackOrientedBernoulli(i).beta;
            predictedMeasurement = observationMatrixStack_k(:,:,i)*trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
            for j = 1:numDetections
                currentMeasCov = Z(8,j)^2*eye(measurementDim)+parameters.objectExtent;
                rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
                predictedCov = observationMatrixStack_k(:,:,i)*trackOrientedBernoulli(i).covariance(:,:,end)*observationMatrixStack_k(:,:,i)';
                measLik(j,i) = measLik(j,i)*mvnpdf(Z(1:3,j)',predictedMeasurement',rotatedMeasCov+predictedCov);
            end
        end
    end
    % compute the measurement likelihood for each lane marking detection
    % point being generated by an undetected lane line
    measLik(:,end) = PoissonUndetected.weight*PoissonUndetected.alpha/PoissonUndetected.beta+parameters.PoissonClutterIntensity;

    % for each measurement, find its most likly source (a Bernoulli or PPP)
    [~,I] = max(measLik,[],2);

    if ~isempty(Z)
        for i = 1:numBernoulli
            % find indices of measurements associated to the i-th Bernoulli
            idx = find(I==i);
            % check these measurements clustering information given by
            % detector
            clusterIDs = Z(4,idx);
            % find unique cluster IDs
            uniqueClusterIDs = unique(clusterIDs);
            numUniqueClusterIDs = length(uniqueClusterIDs);
            % for each unique cluster, compute the mean of the measurement
            % likelihoods being associated to this cluster
            measLikCluster = zeros(numUniqueClusterIDs,1);
            for j = 1:numUniqueClusterIDs
                measLikCluster(j) = mean(measLik(idx(clusterIDs==uniqueClusterIDs(j)),i));
            end
            % find the most likely cluster
            [~,maxLikClusterID] = max(measLikCluster);
            % find the indices of measurements that are in a different
            % cluster than the most likely cluster
            idx_remain = idx(clusterIDs~=uniqueClusterIDs(maxLikClusterID));
            % if there are many such measurements, it means the clustering
            % result given by most likelihood estimation deviates from the
            % clustering result provided by lane detector; in this case,
            % the initial associations of these measurements are set to PPP
            if length(idx_remain) > 6
                measLik(idx_remain,i) = 0;
            end
        end
        [~,I] = max(measLik,[],2);

        % indices of measurements associated to PPP
        binaryIndex = I==numBernoulli+1;
        Z_exist = Z(:,~binaryIndex);
        Z_new = Z(:,binaryIndex);

        % clustering information (from detector) of measurements assigned
        % to PPP 
        clusterIndexes = unique(Z_new(4,:))+1;
        % number of clusters
        numCentral = length(clusterIndexes);
        clusters = cell(numCentral,1);
        centralIndexes = zeros(numCentral,1);
        centralMeasBinary = false(numDetections,numCentral);
        for j = 1:numCentral
            % for each cluster, find indices of measurements in that
            % cluster
            idx = find(Z_new(4,:)==clusterIndexes(j)-1);
            % set the index of the Bernoulli component to the index of the
            % largest measurement index in this cluster
            centralIndexes(j) = idx(end);
            % extract measurements within this cluster
            clusters{j} = Z_new(:,idx);
            % create binary representation of clustering information
            centralMeasBinary(idx,j) = true;
            % reorder the measurements within this cluster such that
            % measurement closer to the central has a larger index
            [~,sortedIdx] = sort(sum((Z_new(1:3,idx)-mean(Z_new(1:3,idx),2)).^2,1),'descend');
            Z_new(:,idx) = Z_new(:,idx(sortedIdx));
        end
        Z = [Z_new Z_exist];
        I = I(Z(end,:));
        Z = Z(1:end-1,:);
    else
        numCentral = 0;
    end

    % Initialization of blocked Gibbs sampling
    localHypothesisTree = repmat(struct('measAssoc',[],'existence',[],'numControlPoints',[], ...
        'mean',[],'covariance',[],'alpha',[],'beta',[], ...
        'startTime',[],'discreteStartTime',[],'endTime',[],'endTimeProb',[]),[numBernoulli+numDetections,1]);

    sampleExistence = zeros(numBernoulli+numDetections,1);
    sampleState = zeros(stateDim*numControlPoints,numBernoulli+numDetections);
    sampleEndTimeProb = zeros(numBernoulli+numDetections,timeStep);
    samplePoissonObjectRate = zeros(numBernoulli+numDetections,1);

    % draw samples of trajectories (the latest three control points)
    % conditioned on the initial data association
    for i = 1:numBernoulli
        if trackOrientedBernoulli(i).isAlive
            measAssoc = I==i;
            if any(measAssoc)
                % measurement update
                currentMeasurements = Z(:,measAssoc);
                
                numCurrentMeasurements = size(currentMeasurements,2);

                weightedSumMeas = zeros(measurementDim,1);
                sumInverseMeasCov = zeros(measurementDim);
                for iota = 1:numCurrentMeasurements
                    % currentMeasurements(5,iota): single/double line
                    % currentMeasurements(6,iota): type
                    % currentMeasurements(7,iota): color
                    
                    currentMeasCov = currentMeasurements(8,iota)^2*eye(measurementDim)+parameters.objectExtent;
                    rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
                    inverseMeasCov = eye(measurementDim)/rotatedMeasCov;
                    sumInverseMeasCov = sumInverseMeasCov+inverseMeasCov;
                    measEta = inverseMeasCov*currentMeasurements(1:3,iota);
                    weightedSumMeas = weightedSumMeas+measEta;
                end

                observationNoiseCovarianceStack = eye(measurementDim)/sumInverseMeasCov;
                measurementStack = observationNoiseCovarianceStack*weightedSumMeas;
                predictedMeasurement = observationMatrixStack_k(:,:,i)*trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                innovation = measurementStack-predictedMeasurement;
                innovationCovariance = observationMatrixStack_k(:,:,i)*trackOrientedBernoulli(i).covariance(:,:,end)*observationMatrixStack_k(:,:,i)'+observationNoiseCovarianceStack;
                innovationCovarianceInverse = eye(stateDim)/innovationCovariance;

                KalmanGain = trackOrientedBernoulli(i).covariance(:,:,end)*observationMatrixStack_k(:,:,i)'*innovationCovarianceInverse;
                updatedMean = trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end)+KalmanGain*innovation;
                updatedCovariance = (eye(stateDim*numControlPoints)-KalmanGain*observationMatrixStack_k(:,:,i))*trackOrientedBernoulli(i).covariance(:,:,end);
                updatedCovariance = (updatedCovariance + updatedCovariance')/2;

                updatedAlpha = trackOrientedBernoulli(i).alpha+numCurrentMeasurements;
                updatedBeta = trackOrientedBernoulli(i).beta+1;

                endTimeProb = [zeros(1,timeStep-1) 1];

                localHypothesisTree(i).measAssoc = measAssoc;
                localHypothesisTree(i).existence = 1;
                localHypothesisTree(i).mean = updatedMean;
                localHypothesisTree(i).covariance = updatedCovariance;
                localHypothesisTree(i).alpha = updatedAlpha;
                localHypothesisTree(i).beta = updatedBeta;
                localHypothesisTree(i).endTimeProb = endTimeProb;

                localHypothesisTree(i).numControlPoints = trackOrientedBernoulli(i).numControlPoints;
                localHypothesisTree(i).startTime = trackOrientedBernoulli(i).startTime;
                localHypothesisTree(i).discreteStartTime = trackOrientedBernoulli(i).discreteStartTime;
                localHypothesisTree(i).endTime = trackOrientedBernoulli(i).endTime;

                sampleExistence(i) = 1;
                sampleState(:,i) = mvnrnd(updatedMean',updatedCovariance)';
                samplePoissonObjectRate(i) = gamrnd(updatedAlpha,1/updatedBeta);
                sampleEndTimeProb(i,:) = endTimeProb;
            else
                % missed detection
                effectiveDetectionProb = trackOrientedBernoulli(i).endTimeProb(timeStep)*(1-(trackOrientedBernoulli(i).beta/(trackOrientedBernoulli(i).beta+1))^trackOrientedBernoulli(i).alpha);
                temp = trackOrientedBernoulli(i).existence*(1-effectiveDetectionProb);
                missDetectedLik = temp+1-trackOrientedBernoulli(i).existence;
                updatedMissExistence = temp/missDetectedLik;
                updatedAliveProb = trackOrientedBernoulli(i).endTimeProb;
                updatedAliveProb(timeStep) = updatedAliveProb(timeStep)*(trackOrientedBernoulli(i).beta/(trackOrientedBernoulli(i).beta+1))^trackOrientedBernoulli(i).alpha;
                updatedAliveProb = updatedAliveProb/sum(updatedAliveProb);

                localHypothesisTree(i).measAssoc = false(numDetections,1);
                localHypothesisTree(i).existence = updatedMissExistence;
                localHypothesisTree(i).numControlPoints = trackOrientedBernoulli(i).numControlPoints;
                localHypothesisTree(i).mean = trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                localHypothesisTree(i).covariance = trackOrientedBernoulli(i).covariance(:,:,end);
                localHypothesisTree(i).alpha = trackOrientedBernoulli(i).alpha;
                localHypothesisTree(i).beta = trackOrientedBernoulli(i).beta+1;
                localHypothesisTree(i).startTime = trackOrientedBernoulli(i).startTime;
                localHypothesisTree(i).discreteStartTime = trackOrientedBernoulli(i).discreteStartTime;
                localHypothesisTree(i).endTime = trackOrientedBernoulli(i).endTime;
                localHypothesisTree(i).endTimeProb = updatedAliveProb;

                % for the first iteration, no random sampling
                if parameters.enableObjectExistenceSampling
                    if updatedMissExistence >= 0.5
                        sampleExistence(i) = 1;
                        if updatedAliveProb(timeStep) == max(updatedAliveProb)
                            sampleState(:,i) = trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                            samplePoissonObjectRate(i) = trackOrientedBernoulli(i).alpha/(trackOrientedBernoulli(i).beta+1);
                            sampleEndTimeProb(i,:) = [zeros(1,timeStep-1) 1];
                        else
                            updatedAliveProb(timeStep) = 0;
                            sampleEndTimeProb(i,:) = updatedAliveProb/sum(updatedAliveProb);
                        end
                    end
                else
                    sampleExistence(i) = updatedMissExistence;
                    sampleState(:,i) = trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                    samplePoissonObjectRate(i) = trackOrientedBernoulli(i).alpha/(trackOrientedBernoulli(i).beta+1);
                    sampleEndTimeProb(i,:) = updatedAliveProb;
                end
            end
        end
    end

    % each cluster creates a newly detected objects
    for j = 1:numCentral
        numMeasurements = size(clusters{j},2);

        newAlpha = PoissonUndetected.alpha+numMeasurements;
        newBeta = PoissonUndetected.beta+1;
        l_gamma = gammaln(newAlpha)-gammaln(PoissonUndetected.alpha)+PoissonUndetected.alpha*log(PoissonUndetected.beta)-newAlpha*log(newBeta);

        % measurement-driven initialization is considered here, see
        % multi-lane tracking for point objects for model-based
        % initialization using mean and covariance in Poisson intensity
        initialState = [mean(clusters{j}(1:3,:),2)+rotationMatrix*[-model_based_init_x;0;0];mean(clusters{j}(1:3,:),2);mean(clusters{j}(1:3,:),2)+rotationMatrix*[model_based_init_x;0;0]];
        initialCov = rotationMatrix*diag([model_based_init_x/2 1 0]).^2*rotationMatrix';
        initialCov = blkdiag(initialCov,initialCov,initialCov);

        zeta_all = -1/2*numMeasurements*measurementDim*log(2*pi);
        weightedSumMeas = zeros(measurementDim,1);
        sumInverseMeasCov = zeros(measurementDim);
        for iota = 1:numMeasurements
            currentMeasCov = clusters{j}(8,iota)^2*eye(measurementDim)+parameters.newObjectExtent;
            rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
            inverseMeasCov = eye(measurementDim)/rotatedMeasCov;
            sumInverseMeasCov = sumInverseMeasCov+inverseMeasCov;
            measEta = inverseMeasCov*clusters{j}(1:3,iota);
            weightedSumMeas = weightedSumMeas+measEta;
            zeta_all = zeta_all-1/2*(-log(det(inverseMeasCov))+measEta'/inverseMeasCov*measEta);
        end
        zeta_n = -1/2*(measurementDim*log(2*pi)-log(det(sumInverseMeasCov))+weightedSumMeas'/sumInverseMeasCov*weightedSumMeas);

        observationNoiseCovarianceStack = eye(measurementDim)/sumInverseMeasCov;
        measurementStack = observationNoiseCovarianceStack*weightedSumMeas;

        observationMatrixStack = parameters.observationMatrix(0,0);
        predictedMeasurement = observationMatrixStack*initialState;
        innovation = measurementStack-predictedMeasurement;
        innovationCovariance = observationMatrixStack*initialCov*observationMatrixStack'+observationNoiseCovarianceStack;
        innovationCovarianceInverse = eye(stateDim)/innovationCovariance;
        mahalanobisDistance = innovation'*innovationCovarianceInverse*innovation;
        measurementLikelihood = -mahalanobisDistance/2-1/2*(log(2*pi)*measurementDim+log(abs(det(innovationCovariance))))+zeta_all-zeta_n;
        associationLikelihood = log(PoissonUndetected.weight)+measurementLikelihood+l_gamma;

        KalmanGain = initialCov*observationMatrixStack'*innovationCovarianceInverse;
        newMean = initialState+KalmanGain*innovation;
        newCovariance = (eye(stateDim*numControlPoints)-KalmanGain*observationMatrixStack)*initialCov;

        % note that in standard PMBM filtering recursion for extended objects,
        % the Bernoulli density for newly detected object only has uncertain
        % existence probability when "numMeasurements = 1". Here, we use center
        % detections (not edge pairs), so the condition remains "numMeasurements <= 1"
        % for uncertain existence probability
        if numMeasurements <= 1
            newLikelihood = log(exp(associationLikelihood) + parameters.PoissonClutterIntensity^numMeasurements);
            newExistence = exp(associationLikelihood-newLikelihood);
        else
            newExistence = 1;
        end

        endTimeProb = [zeros(1,timeStep-1) 1];

        localHypothesisTree(centralIndexes(j)+numBernoulli).measAssoc = centralMeasBinary(:,j);
        localHypothesisTree(centralIndexes(j)+numBernoulli).existence = newExistence;
        localHypothesisTree(centralIndexes(j)+numBernoulli).numControlPoints = numControlPoints;
        localHypothesisTree(centralIndexes(j)+numBernoulli).mean = newMean;
        localHypothesisTree(centralIndexes(j)+numBernoulli).covariance = newCovariance;
        localHypothesisTree(centralIndexes(j)+numBernoulli).alpha = newAlpha;
        localHypothesisTree(centralIndexes(j)+numBernoulli).beta = newBeta;
        localHypothesisTree(centralIndexes(j)+numBernoulli).startTime = measurementTime;
        localHypothesisTree(centralIndexes(j)+numBernoulli).discreteStartTime = timeStep;
        localHypothesisTree(centralIndexes(j)+numBernoulli).endTime = timeStep;
        localHypothesisTree(centralIndexes(j)+numBernoulli).endTimeProb = endTimeProb;

        if parameters.enableObjectExistenceSampling
            if newExistence >= 0.5
                sampleExistence(centralIndexes(j)+numBernoulli) = 1;
                sampleState(:,centralIndexes(j)+numBernoulli) = newMean;
                samplePoissonObjectRate(centralIndexes(j)+numBernoulli) = newAlpha/newBeta;
                sampleEndTimeProb(centralIndexes(j)+numBernoulli,:) = endTimeProb;
            end
        else
            sampleExistence(centralIndexes(j)+numBernoulli) = newExistence;
            sampleState(:,centralIndexes(j)+numBernoulli) = newMean;
            samplePoissonObjectRate(centralIndexes(j)+numBernoulli) = newAlpha/newBeta;
            sampleEndTimeProb(centralIndexes(j)+numBernoulli,:) = endTimeProb;
        end
    end

    % Gibbs sampling
    existenceGibbs = zeros(numBernoulli+numDetections,parameters.numGibbsIterations);
    meanGibbs = zeros(stateDim*numControlPoints,numBernoulli+numDetections,parameters.numGibbsIterations);
    PoissonObjectRateGibbs = zeros(numBernoulli+numDetections,parameters.numGibbsIterations);
    endTimeProbGibbs = zeros(numBernoulli+numDetections,timeStep,parameters.numGibbsIterations);

    for iter = 1:parameters.numGibbsIterations
        % sampling data association

        categoricalDist = -inf(numDetections,numBernoulli+numDetections);
        for i = 1:numBernoulli
            if trackOrientedBernoulli(i).isAlive
                categoricalDist(:,i) = log(sampleExistence(i)*sampleEndTimeProb(i,timeStep))+log(samplePoissonObjectRate(i))-log(parameters.PoissonClutterIntensity);
                predictedMeasurement = observationMatrixStack_k(:,:,i)*sampleState(:,i);
                for j = 1:numDetections
                    currentMeasCov = Z(8,j)^2*eye(measurementDim)+parameters.objectExtent;
                    rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
                    categoricalDist(j,i) = categoricalDist(j,i)+log_mvnpdf(Z(1:3,j)',predictedMeasurement',rotatedMeasCov);
                end
            end
        end
        observationMatrixStack = parameters.observationMatrix(0,0);
        for i = numBernoulli+1:numBernoulli+numDetections
            if sampleExistence(i) > 0
                categoricalDist(1:i-numBernoulli,i) = log(sampleExistence(i))+log(samplePoissonObjectRate(i))-log(parameters.PoissonClutterIntensity);
                predictedMeasurement = observationMatrixStack*sampleState(:,i);
                for j = 1:i-numBernoulli
                    currentMeasCov = Z(8,j)^2*eye(measurementDim)+parameters.newObjectExtent;
                    rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
                    categoricalDist(j,i) = categoricalDist(j,i)+log_mvnpdf(Z(1:3,j)',predictedMeasurement',rotatedMeasCov);
                end
                categoricalDist(1:i-numBernoulli,i) = log(exp(categoricalDist(1:i-numBernoulli,i))+1-sampleExistence(i));
            else
                categoricalDist(1:i-numBernoulli,i) = 0;
            end
        end

        categoricalDist = exp(categoricalDist - max(categoricalDist,[],2));
        categoricalDist = categoricalDist./sum(categoricalDist,2);

        measAssoc = zeros(numDetections,1);
        for j = 1:numDetections
            measAssoc(j) = find(rand < cumsum(categoricalDist(j,:)),1);
        end

        sampleExistence = zeros(numBernoulli+numDetections,1);
        sampleState = zeros(stateDim*numControlPoints,numBernoulli+numDetections);
        samplePoissonObjectRate = zeros(numBernoulli+numDetections,1);
        sampleEndTimeProb = zeros(numBernoulli+numDetections,timeStep);

        % update of previously detected objects
        for i = 1:numBernoulli
            if trackOrientedBernoulli(i).isAlive
                currentMeasAssoc = measAssoc==i;
                % check if this local hypothesis has already been created 
                idx = find(all(localHypothesisTree(i).measAssoc-currentMeasAssoc == 0,1),1);
                if ~isempty(idx)
                    if parameters.enableObjectExistenceSampling
                        if localHypothesisTree(i).existence(idx) > rand
                            sampleExistence(i) = 1;
                            updatedAliveProb = localHypothesisTree(i).endTimeProb(idx,:);
                            if updatedAliveProb(timeStep) > rand
                                sampleState(:,i) = mvnrnd(localHypothesisTree(i).mean(:,idx)',localHypothesisTree(i).covariance(:,:,idx))';
                                samplePoissonObjectRate(i) = gamrnd(localHypothesisTree(i).alpha(idx),1/localHypothesisTree(i).beta(idx));
                                sampleEndTimeProb(i,:) = [zeros(1,timeStep-1) 1];
                            else
                                updatedAliveProb(timeStep) = 0;
                                sampleEndTimeProb(i,:) = updatedAliveProb/sum(updatedAliveProb);
                            end
                        end
                    else
                        sampleExistence(i) = localHypothesisTree(i).existence(idx);
                        sampleState(:,i) = mvnrnd(localHypothesisTree(i).mean(:,idx)',localHypothesisTree(i).covariance(:,:,idx))';
                        samplePoissonObjectRate(i) = gamrnd(localHypothesisTree(i).alpha(idx),1/localHypothesisTree(i).beta(idx));
                        sampleEndTimeProb(i,:) = localHypothesisTree(i).endTimeProb(idx,:);
                    end
                else
                    % create a new local hypothesis
                    localHypothesisTree(i).measAssoc(:,end+1) = currentMeasAssoc;
                    localHypothesisTree(i).numControlPoints(:,end+1) = trackOrientedBernoulli(i).numControlPoints;
                    localHypothesisTree(i).startTime(:,end+1) = trackOrientedBernoulli(i).startTime;
                    localHypothesisTree(i).discreteStartTime(:,end+1) = trackOrientedBernoulli(i).discreteStartTime;
                    localHypothesisTree(i).endTime(:,end+1) = trackOrientedBernoulli(i).endTime;

                    if ~any(currentMeasAssoc)
                        % missed detection hypothesis
                        effectiveDetectionProb = trackOrientedBernoulli(i).endTimeProb(timeStep)*(1-(trackOrientedBernoulli(i).beta/(trackOrientedBernoulli(i).beta+1))^trackOrientedBernoulli(i).alpha);
                        temp = trackOrientedBernoulli(i).existence*(1-effectiveDetectionProb);
                        missDetectedLik = temp+1-trackOrientedBernoulli(i).existence;
                        updatedMissExistence = temp/missDetectedLik;
                        updatedAliveProb = trackOrientedBernoulli(i).endTimeProb;
                        updatedAliveProb(timeStep) = updatedAliveProb(timeStep)*(trackOrientedBernoulli(i).beta/(trackOrientedBernoulli(i).beta+1))^trackOrientedBernoulli(i).alpha;
                        updatedAliveProb = updatedAliveProb/(1-effectiveDetectionProb);

                        localHypothesisTree(i).existence(end+1) = updatedMissExistence;
                        localHypothesisTree(i).mean(:,end+1) = trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                        localHypothesisTree(i).covariance(:,:,end+1) = trackOrientedBernoulli(i).covariance(:,:,end);
                        localHypothesisTree(i).alpha(end+1) = trackOrientedBernoulli(i).alpha;
                        localHypothesisTree(i).beta(end+1) = trackOrientedBernoulli(i).beta+1;
                        localHypothesisTree(i).endTimeProb(end+1,:) = updatedAliveProb;

                        if parameters.enableObjectExistenceSampling
                            if updatedMissExistence > rand
                                sampleExistence(i) = 1;
                                if updatedAliveProb(timeStep) > rand
                                    sampleState(:,i) = mvnrnd(trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end)',trackOrientedBernoulli(i).covariance(:,:,end))';
                                    samplePoissonObjectRate(i) = gamrnd(trackOrientedBernoulli(i).alpha,1/(trackOrientedBernoulli(i).beta+1));
                                    sampleEndTimeProb(i,:) = [zeros(1,timeStep-1) 1];
                                else
                                    updatedAliveProb(timeStep) = 0;
                                    sampleEndTimeProb(i,:) = updatedAliveProb/sum(updatedAliveProb);
                                end
                            end
                        else
                            sampleExistence(i) = updatedMissExistence;
                            sampleState(:,i) = mvnrnd(trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end)',trackOrientedBernoulli(i).covariance(:,:,end))';
                            samplePoissonObjectRate(i) = gamrnd(trackOrientedBernoulli(i).alpha,1/(trackOrientedBernoulli(i).beta+1));
                            sampleEndTimeProb(i,:) = updatedAliveProb;
                        end
                    else
                        % measurement update hypothesis
                        currentMeasurements = Z(:,currentMeasAssoc);
                        numCurrentMeasurements = size(currentMeasurements,2);

                        weightedSumMeas = zeros(measurementDim,1);
                        sumInverseMeasCov = zeros(measurementDim);
                        for iota = 1:numCurrentMeasurements
                            currentMeasCov = currentMeasurements(8,iota)^2*eye(measurementDim)+parameters.objectExtent;
                            rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
                            inverseMeasCov = eye(measurementDim)/rotatedMeasCov;
                            sumInverseMeasCov = sumInverseMeasCov+inverseMeasCov;
                            measEta = inverseMeasCov*currentMeasurements(1:3,iota);
                            weightedSumMeas = weightedSumMeas+measEta;
                        end

                        observationNoiseCovarianceStack = eye(measurementDim)/sumInverseMeasCov;
                        measurementStack = observationNoiseCovarianceStack*weightedSumMeas;
                        predictedMeasurement = observationMatrixStack_k(:,:,i)*trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                        innovation = measurementStack-predictedMeasurement;
                        innovationCovariance = observationMatrixStack_k(:,:,i)*trackOrientedBernoulli(i).covariance(:,:,end)*observationMatrixStack_k(:,:,i)'+observationNoiseCovarianceStack;
                        innovationCovarianceInverse = eye(stateDim)/innovationCovariance;

                        KalmanGain = trackOrientedBernoulli(i).covariance(:,:,end)*observationMatrixStack_k(:,:,i)'*innovationCovarianceInverse;
                        updatedMean = trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end)+KalmanGain*innovation;
                        updatedCovariance = (eye(stateDim*numControlPoints)-KalmanGain*observationMatrixStack_k(:,:,i))*trackOrientedBernoulli(i).covariance(:,:,end);
                        updatedCovariance = (updatedCovariance + updatedCovariance')/2 + 1e-4*eye(stateDim*numControlPoints);

                        updatedAlpha = trackOrientedBernoulli(i).alpha+numCurrentMeasurements;
                        updatedBeta = trackOrientedBernoulli(i).beta+1;

                        endTimeProb = [zeros(1,timeStep-1) 1];

                        localHypothesisTree(i).existence(end+1) = 1;
                        localHypothesisTree(i).mean(:,end+1) = updatedMean;
                        localHypothesisTree(i).covariance(:,:,end+1) = updatedCovariance;
                        localHypothesisTree(i).alpha(end+1) = updatedAlpha;
                        localHypothesisTree(i).beta(end+1) = updatedBeta;
                        localHypothesisTree(i).endTimeProb(end+1,:) = endTimeProb;

                        sampleExistence(i) = 1;
                        sampleState(:,i) = mvnrnd(updatedMean',updatedCovariance)';
                        samplePoissonObjectRate(i) = gamrnd(updatedAlpha,1/updatedBeta);
                        sampleEndTimeProb(i,:) = endTimeProb;
                    end
                end
            end
        end

        % update of newly detected objects
        for i = numBernoulli+1:numBernoulli+numDetections
            currentMeasAssoc = measAssoc==i;
            if any(currentMeasAssoc)
                if isempty(localHypothesisTree(i).measAssoc)
                    idx = [];
                else
                    idx = find(all(localHypothesisTree(i).measAssoc-currentMeasAssoc == 0,1),1);
                end
                % check if this local hypothesis has already been created
                if ~isempty(idx)
                    if parameters.enableObjectExistenceSampling
                        if localHypothesisTree(i).existence(idx) > rand
                            sampleExistence(i) = 1;
                            sampleState(:,i) = mvnrnd(localHypothesisTree(i).mean(:,idx)',localHypothesisTree(i).covariance(:,:,idx))';
                            samplePoissonObjectRate(i) = gamrnd(localHypothesisTree(i).alpha(idx),1/localHypothesisTree(i).beta(idx));
                            sampleEndTimeProb(i,:) = localHypothesisTree(i).endTimeProb(idx,:);
                        end
                    else
                        sampleExistence(i) = localHypothesisTree(i).existence(idx);
                        sampleState(:,i) = mvnrnd(localHypothesisTree(i).mean(:,idx)',localHypothesisTree(i).covariance(:,:,idx))';
                        samplePoissonObjectRate(i) = gamrnd(localHypothesisTree(i).alpha(idx),1/localHypothesisTree(i).beta(idx));
                        sampleEndTimeProb(i,:) = localHypothesisTree(i).endTimeProb(idx,:);
                    end
                else
                    currentMeasurements = Z(:,currentMeasAssoc);
                    numMeasurements = size(currentMeasurements,2);

                    newAlpha = PoissonUndetected.alpha+numMeasurements;
                    newBeta = PoissonUndetected.beta+1;
                    l_gamma = gammaln(newAlpha)-gammaln(PoissonUndetected.alpha)+PoissonUndetected.alpha*log(PoissonUndetected.beta)-newAlpha*log(newBeta);

                    initialState = [mean(currentMeasurements(1:3,:),2)+rotationMatrix*[-7;0;0];mean(currentMeasurements(1:3,:),2);mean(currentMeasurements(1:3,:),2)+rotationMatrix*[7;0;0]];
                    initialCov = rotationMatrix*diag([3.5 1 0]).^2*rotationMatrix';
                    initialCov = blkdiag(initialCov,initialCov,initialCov);

                    zeta_all = -1/2*numMeasurements*measurementDim*log(2*pi);
                    weightedSumMeas = zeros(measurementDim,1);
                    sumInverseMeasCov = zeros(measurementDim);
                    for iota = 1:numMeasurements
                        currentMeasCov = currentMeasurements(8,iota)^2*eye(measurementDim)+parameters.newObjectExtent;
                        rotatedMeasCov = rotationMatrix*currentMeasCov*rotationMatrix';
                        inverseMeasCov = eye(measurementDim)/rotatedMeasCov;
                        sumInverseMeasCov = sumInverseMeasCov+inverseMeasCov;
                        measEta = inverseMeasCov*currentMeasurements(1:3,iota);
                        weightedSumMeas = weightedSumMeas+measEta;
                        zeta_all = zeta_all-1/2*(-log(det(inverseMeasCov))+measEta'/inverseMeasCov*measEta);
                    end
                    zeta_n = -1/2*(measurementDim*log(2*pi)-log(det(sumInverseMeasCov))+weightedSumMeas'/sumInverseMeasCov*weightedSumMeas);

                    observationMatrixStack = parameters.observationMatrix(0,0);
                    predictedMeasurement = observationMatrixStack*initialState;
                    observationNoiseCovarianceStack = eye(measurementDim)/sumInverseMeasCov;
                    measurementStack = observationNoiseCovarianceStack*weightedSumMeas;

                    innovation = measurementStack-predictedMeasurement;
                    innovationCovariance = observationMatrixStack*initialCov*observationMatrixStack'+observationNoiseCovarianceStack;
                    innovationCovarianceInverse = eye(stateDim)/innovationCovariance;
                    mahalanobisDistance = innovation'*innovationCovarianceInverse*innovation;
                    measurementLikelihood = -mahalanobisDistance/2-1/2*(log(2*pi)*measurementDim+log(abs(det(innovationCovariance))))+zeta_all-zeta_n;
                    associationLikelihood = log(PoissonUndetected.weight)+measurementLikelihood+l_gamma;

                    KalmanGain = initialCov*observationMatrixStack'*innovationCovarianceInverse;
                    updatedMean = initialState+KalmanGain*innovation;
                    updatedCovariance = (eye(stateDim*numControlPoints)-KalmanGain*observationMatrixStack)*initialCov;
                    updatedCovariance = (updatedCovariance+updatedCovariance')/2;

                    if numMeasurements <= 1
                        newLikelihood = log(exp(associationLikelihood) + parameters.PoissonClutterIntensity^numMeasurements);
                        updatedExistence = exp(associationLikelihood-newLikelihood);
                    else
                        updatedExistence = 1;
                    end

                    endTimeProb = [zeros(1,timeStep-1) 1];

                    localHypothesisTree(i).measAssoc(:,end+1) = currentMeasAssoc;
                    localHypothesisTree(i).numControlPoints(:,end+1) = numControlPoints;
                    localHypothesisTree(i).existence(end+1) = updatedExistence;
                    localHypothesisTree(i).mean(:,end+1) = updatedMean;
                    if isempty(localHypothesisTree(i).covariance)
                        localHypothesisTree(i).covariance = updatedCovariance;
                    else
                        localHypothesisTree(i).covariance(:,:,end+1) = updatedCovariance;
                    end
                    localHypothesisTree(i).alpha(end+1) = newAlpha;
                    localHypothesisTree(i).beta(end+1) = newBeta;
                    localHypothesisTree(i).startTime(:,end+1) = measurementTime;
                    localHypothesisTree(i).discreteStartTime(:,end+1) = timeStep;
                    localHypothesisTree(i).endTime(:,end+1) = timeStep;
                    localHypothesisTree(i).endTimeProb(end+1,:) = endTimeProb;

                    if parameters.enableObjectExistenceSampling
                        if updatedExistence > rand
                            sampleExistence(i) = 1;
                            sampleState(:,i) = mvnrnd(updatedMean',updatedCovariance);
                            samplePoissonObjectRate(i) = gamrnd(newAlpha,1/newBeta);
                            sampleEndTimeProb(i,:) = endTimeProb;
                        end
                    else
                        sampleExistence(i) = updatedExistence;
                        sampleState(:,i) = mvnrnd(updatedMean',updatedCovariance);
                        samplePoissonObjectRate(i) = gamrnd(newAlpha,1/newBeta);
                        sampleEndTimeProb(i,:) = endTimeProb;
                    end
                end
            end
        end

        existenceGibbs(:,iter) = sampleExistence;
        meanGibbs(:,:,iter) = sampleState;
        PoissonObjectRateGibbs(:,iter) = samplePoissonObjectRate;
        endTimeProbGibbs(:,:,iter) = sampleEndTimeProb;
    end

    % discard burn-in samples
    validExistenceSamples = existenceGibbs(:,parameters.burnInIterations+1:end);
    validMeanSamples = meanGibbs(:,:,parameters.burnInIterations+1:end);
    validPoissonObjectRateSamples = PoissonObjectRateGibbs(:,parameters.burnInIterations+1:end);
    validEndTimeProbSamples = endTimeProbGibbs(:,:,parameters.burnInIterations+1:end);

    % sample-based MB approximation by matching the statistics
    trackOrientedBernoulli = [trackOrientedBernoulli;repmat(struct('existence',[],'numControlPoints',[], ...
        'mean',[],'covariance',[],'alpha',[],'beta',[], ...
        'startTime',[],'discreteStartTime',[],'endTime',[],'endTimeProb',[],'isAlive',[],'isSpawn',[]),[numDetections,1])];
    for i = 1:numBernoulli+numDetections
        if i <= numBernoulli && trackOrientedBernoulli(i).isAlive || i > numBernoulli
            % extract existence probabilities
            trackOrientedBernoulli(i).existence = mean(validExistenceSamples(i,:));
            if trackOrientedBernoulli(i).existence > 0
                aliveProbSamples = validExistenceSamples(i,:).*squeeze(validEndTimeProbSamples(i,timeStep,:))';
                % extract the pmf of number of control points conditioned
                % on existence
                if timeStep == 1
                    trackOrientedBernoulli(i).endTimeProb = validExistenceSamples(i,:)*squeeze(validEndTimeProbSamples(i,:,:))/sum(validExistenceSamples(i,:));
                else
                    trackOrientedBernoulli(i).endTimeProb = validExistenceSamples(i,:)*squeeze(validEndTimeProbSamples(i,:,:))'/sum(validExistenceSamples(i,:));
                end
                numAliveSamples = length(find(aliveProbSamples));
                % extract the mean and covariance
                if numAliveSamples >= 1
                    tempSum = sum(aliveProbSamples);
                    squeezedMean = squeeze(validMeanSamples(:,i,:));
                    if i <= numBernoulli
                        trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end) = squeezedMean*aliveProbSamples'/tempSum;
                        if numAliveSamples > 1
                            diffMean = squeezedMean-trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                            trackOrientedBernoulli(i).covariance(:,:,end) = (aliveProbSamples.*diffMean)*diffMean'/tempSum;
                        else
                            trackOrientedBernoulli(i).covariance(:,:,end) = zeros(stateDim*numControlPoints);
                        end
                    else
                        trackOrientedBernoulli(i).isAlive = true;
                        trackOrientedBernoulli(i).isSpawn = false;
                        trackOrientedBernoulli(i).mean = squeezedMean*aliveProbSamples'/tempSum;
                        if numAliveSamples > 1
                            diffMean = squeezedMean-trackOrientedBernoulli(i).mean;
                            trackOrientedBernoulli(i).covariance = (aliveProbSamples.*diffMean)*diffMean'/tempSum;
                        else
                            trackOrientedBernoulli(i).covariance(:,:,end) = zeros(stateDim*numControlPoints);
                        end
                    end
                    idx = aliveProbSamples > parameters.aliveThreshold;
                    [trackOrientedBernoulli(i).alpha,trackOrientedBernoulli(i).beta,invalid] = gammaDistMLE(validPoissonObjectRateSamples(i,idx)',aliveProbSamples(idx)');
                    if invalid
                        trackOrientedBernoulli(i).endTimeProb(end) = 0;
                        trackOrientedBernoulli(i).endTimeProb = trackOrientedBernoulli(i).endTimeProb/sum(trackOrientedBernoulli(i).endTimeProb);
                    end
                end
                trackOrientedBernoulli(i).numControlPoints = localHypothesisTree(i).numControlPoints(1);
                trackOrientedBernoulli(i).startTime = localHypothesisTree(i).startTime(1);
                trackOrientedBernoulli(i).discreteStartTime = localHypothesisTree(i).discreteStartTime(1);
                trackOrientedBernoulli(i).endTime = localHypothesisTree(i).endTime(1);
            end
        end
    end

    % prune Bernoulli components with small existence probability
    keepIndex = [trackOrientedBernoulli.existence] > parameters.pruneThreshold;
    trackOrientedBernoulli = trackOrientedBernoulli(keepIndex);

    % prune Bernoulli components representing terminated B-spline
    % trajectories with small existence probability such that these
    % B-spline trajectories will never be reported in subsequent filtering
    % steps
    removeIndex = [trackOrientedBernoulli.isAlive] == 0 & [trackOrientedBernoulli.existence] < parameters.objectDetectionThreshold;
    trackOrientedBernoulli = trackOrientedBernoulli(~removeIndex);

    % PPP misdetection
    PoissonUndetected.weight = PoissonUndetected.weight.*(PoissonUndetected.beta./(PoissonUndetected.beta+1)).^PoissonUndetected.alpha;

    % extract estimates
    stateSeqEstimates = [];
    for i = 1:length(trackOrientedBernoulli)
        % extract trajectory estimates from Bernoulli components with large
        % enough existence probabilities
        if trackOrientedBernoulli(i).existence >= parameters.objectDetectionThreshold
            PoissonObjectRateEstimate = trackOrientedBernoulli(i).alpha/trackOrientedBernoulli(i).beta;
            trajectoryEstimate.discreteStartTime = trackOrientedBernoulli(i).discreteStartTime;
            % determine the number of control points based on MAP estimate
            [~,idx] = max(trackOrientedBernoulli(i).endTimeProb);
            trajectoryEstimate.endTime = trackOrientedBernoulli(i).endTime-(length(trackOrientedBernoulli(i).endTimeProb)-idx);
            if length(trackOrientedBernoulli(i).mean) <= stateDim*numControlPoints
                trajectoryEstimate.stateSequence = trackOrientedBernoulli(i).mean;
            else
                trajectoryEstimate.stateSequence = trackOrientedBernoulli(i).mean(1:end-floor((length(trackOrientedBernoulli(i).endTimeProb)-idx)/predInterval)*numControlPoints);
            end
            trajectoryEstimate.numControlPoints = length(trajectoryEstimate.stateSequence)/stateDim;
            trajectoryEstimate.covSequence = trackOrientedBernoulli(i).covariance(:,:,1:trajectoryEstimate.numControlPoints-2);
            trajectoryEstimate.PoissonRate = PoissonObjectRateEstimate;
            stateSeqEstimates = [stateSeqEstimates;trajectoryEstimate];
        end
    end

    if timeStep < totalTimeStep
        % predict undetected objects
        PoissonUndetected.weight = PoissonUndetected.weight*parameters.survivalProbability+PoissonBirth.weight;

        % predict detected objects
        numBernoulli = length(trackOrientedBernoulli);
        idx_spawn = numBernoulli+1;
        for i = 1:numBernoulli
            if trackOrientedBernoulli(i).isAlive
                % only predict alive B-spline trajectories
                if trackOrientedBernoulli(i).endTimeProb(end)*parameters.survivalProbability > parameters.aliveThreshold
                    % check if the current measurement time instant falls outside of
                    % the current time span
                    if measurementTime-trackOrientedBernoulli(i).startTime > (trackOrientedBernoulli(i).numControlPoints-(numControlPoints-1))*parameters.timeInterval
                        trackOrientedBernoulli(i).numControlPoints = trackOrientedBernoulli(i).numControlPoints+1;
                        predictedMean = parameters.transitionMatrix*trackOrientedBernoulli(i).mean(end-stateDim*numControlPoints+1:end);
                        trackOrientedBernoulli(i).mean = [trackOrientedBernoulli(i).mean;predictedMean(end-numControlPoints+1:end)];
                        predictedCovariance = parameters.transitionMatrix*trackOrientedBernoulli(i).covariance(:,:,end)*parameters.transitionMatrix'+parameters.motionNoiseCovariance;
                        trackOrientedBernoulli(i).covariance = cat(3,trackOrientedBernoulli(i).covariance,predictedCovariance);
                    end
                    trackOrientedBernoulli(i).alpha = trackOrientedBernoulli(i).alpha/parameters.gammaObjectEta;
                    trackOrientedBernoulli(i).beta = trackOrientedBernoulli(i).beta/parameters.gammaObjectEta;
                    trackOrientedBernoulli(i).endTime = trackOrientedBernoulli(i).endTime+1;
                    trackOrientedBernoulli(i).endTimeProb = [trackOrientedBernoulli(i).endTimeProb(1:end-1) ...
                        trackOrientedBernoulli(i).endTimeProb(end)*(1-parameters.survivalProbability) ...
                        trackOrientedBernoulli(i).endTimeProb(end)*parameters.survivalProbability];
                else
                    trackOrientedBernoulli(i).isAlive = false;
                end
                % add spawned object
                trackOrientedBernoulli(idx_spawn,1) = trackOrientedBernoulli(i);
                trackOrientedBernoulli(idx_spawn,1).discreteStartTime = timeStep;
                trackOrientedBernoulli(idx_spawn,1).startTime = measurementTime;
                trackOrientedBernoulli(idx_spawn,1).numControlPoints = numControlPoints;
                trackOrientedBernoulli(idx_spawn,1).existence = trackOrientedBernoulli(i).existence*trackOrientedBernoulli(i).endTimeProb(end)*parameters.spawningProb;
                trackOrientedBernoulli(idx_spawn,1).endTimeProb = [zeros(1,timeStep) 1];

                trackOrientedBernoulli(idx_spawn,1).mean = trackOrientedBernoulli(i).mean(end-numControlPoints*stateDim+1:end);
                trackOrientedBernoulli(idx_spawn,1).covariance = trackOrientedBernoulli(i).covariance(:,:,end)+3*parameters.motionNoiseCovariance;

                trackOrientedBernoulli(idx_spawn,1).isSpawn = true;
                idx_spawn = idx_spawn+1;
            end
        end
    end

end
fprintf('\n')

%% Illustration of estimated lane markers

numSamplePoints = 10;
numLane = length(stateSeqEstimates);
controlPointSeqs = {};

interpolatedLane = cell(numLane,1);
for iota = 1:numLane
    controlPoints = stateSeqEstimates(iota).stateSequence;
    %only extract line estimate with at least n control points
    if length(controlPoints) >= stateDim*(numControlPoints+1)
        controlPointSeq.mean = zeros(stateDim*numControlPoints,size(stateSeqEstimates(iota).covSequence,3));
        for i = 1:size(stateSeqEstimates(iota).covSequence,3)
            controlPointSeq.mean(:,i) = controlPoints((i-1)*stateDim+1:(numControlPoints+i-1)*stateDim);
        end
        controlPointSeq.covariance = stateSeqEstimates(iota).covSequence;
        controlPointSeqs{end+1,1} = controlPointSeq;

        controlPoints = reshape(controlPoints,numControlPoints,length(controlPoints)/numControlPoints);
        controlPoints = [controlPoints(:,1) controlPoints controlPoints(:,end)];

        interpolatedPoints = zeros(stateDim, numSamplePoints*(size(controlPoints,2)-(numControlPoints-1)));
        for i = 1:size(controlPoints,2)-(numControlPoints-1)
            samplePoints = zeros(stateDim, numSamplePoints+1);
            for j = 1:numSamplePoints+1
                samplePoints(:,j) = parameters.observationMatrix((j-1)/numSamplePoints*parameters.timeInterval,0)* ...
                    reshape(controlPoints(:,1+(i-1):numControlPoints+(i-1)),stateDim*numControlPoints,1);
            end
            interpolatedPoints(:,(i-1)*(numSamplePoints+1)+1:i*(numSamplePoints+1)) = samplePoints;
        end
        interpolatedLane{iota} = interpolatedPoints;
    end
end


%% Post-processing

% for each sequence of B-spline control points, check the curvature of the
% lane line determined by the first or the last three control points.
% truncate the B-spline control point sequence if the curvature is too
% large

minimumCurvature = 1/20;
controlPointSeqsPostProcessed = controlPointSeqs;

u_t_vec_derivative = @(t,tI) [0 1 2*(t-tI)/timeInterval]';
parameters.velocityMatrix = @(t,tI) kron((basisFunctionMatrix*u_t_vec_derivative(t,tI))', eye(measurementDim));

parameters.accelerationMatrix = kron((basisFunctionMatrix*[0 0 2]')', eye(measurementDim));

numSamplePoints = 10;
numLane = length(controlPointSeqsPostProcessed);
for i = 1:numLane
    numTimeSteps = size(controlPointSeqsPostProcessed{i}.mean,2);
    validTimeSteps = true(numTimeSteps,1);
    minHeadTailLen = min(numTimeSteps,numControlPoints);
    for j = 1:minHeadTailLen
        controlPoints = controlPointSeqsPostProcessed{i}.mean(:,j);
        sampleVel = zeros(stateDim, numSamplePoints+1);
        sampleAcc = zeros(stateDim, numSamplePoints+1);
        sampleCurvature = zeros(numSamplePoints+1,1);
        for k = 1:numSamplePoints+1
            sampleVel(:,k) = parameters.velocityMatrix((k-1)/numSamplePoints*parameters.timeInterval,0)*controlPoints;
            sampleAcc(:,k) = parameters.accelerationMatrix*controlPoints;
            sampleCurvature(k) = norm(cross(sampleVel(:,k), sampleAcc(:,k)))/norm(sampleVel(:,k))^3;
        end
        if any(sampleCurvature > minimumCurvature)
            validTimeSteps(j) = false;
        end
        % controlPointsCov = controlPointSeqsPostProcessed{i}.covariance(:,:,j);
        % for k = 1:numControlPoints
        %     if trace(controlPointsCov(1+stateDim*(k-1):stateDim*k,1+stateDim*(k-1):stateDim*k)) > 3
        %         validTimeSteps(j) = false;
        %         break;
        %     end
        % end
    end
    for j = numTimeSteps-(minHeadTailLen-1):numTimeSteps
        controlPoints = controlPointSeqsPostProcessed{i}.mean(:,j);
        sampleVel = zeros(stateDim, numSamplePoints+1);
        sampleAcc = zeros(stateDim, numSamplePoints+1);
        sampleCurvature = zeros(numSamplePoints+1,1);
        for k = 1:numSamplePoints+1
            sampleVel(:,k) = parameters.velocityMatrix((k-1)/numSamplePoints*parameters.timeInterval,0)*controlPoints;
            sampleAcc(:,k) = parameters.accelerationMatrix*controlPoints;
            sampleCurvature(k) = norm(cross(sampleVel(:,k), sampleAcc(:,k)))/norm(sampleVel(:,k))^3;
        end
        if any(sampleCurvature > minimumCurvature)
            validTimeSteps(j) = false;
        end
        % controlPointsCov = controlPointSeqsPostProcessed{i}.covariance(:,:,j);
        % for k = 1:numControlPoints
        %     if trace(controlPointsCov(1+stateDim*(k-1):stateDim*k,1+stateDim*(k-1):stateDim*k)) > 3
        %         validTimeSteps(j) = false;
        %         break;
        %     end
        % end
    end

    controlPointSeqsPostProcessed{i}.mean = controlPointSeqsPostProcessed{i}.mean(:,validTimeSteps);
    controlPointSeqsPostProcessed{i}.covariance = controlPointSeqsPostProcessed{i}.covariance(:,:,validTimeSteps);
end

numControlPointsPerLane = cellfun(@(x) size(x.mean,2),controlPointSeqsPostProcessed);
controlPointSeqsPostProcessed = controlPointSeqsPostProcessed(numControlPointsPerLane>1);

% interpolation
numLane = length(controlPointSeqsPostProcessed);
interpolatedLane = cell(numLane,1);
for iota = 1:numLane
    firstControlPoints = reshape(controlPointSeqsPostProcessed{iota}.mean(:,1),[stateDim,numControlPoints]);
    controlPoints = [firstControlPoints controlPointSeqsPostProcessed{iota}.mean(end-stateDim+1:end,2:end)];
    controlPoints = [controlPoints(:,1) controlPoints controlPoints(:,end)];
    interpolatedPoints = zeros(stateDim, numSamplePoints*(size(controlPoints,2)-(numControlPoints-1)));
    for i = 1:size(controlPoints,2)-(numControlPoints-1)
        samplePoints = zeros(stateDim, numSamplePoints+1);
        for j = 1:numSamplePoints+1
            samplePoints(:,j) = parameters.observationMatrix((j-1)/numSamplePoints*parameters.timeInterval,0)* ...
                reshape(controlPoints(:,1+(i-1):numControlPoints+(i-1)),stateDim*numControlPoints,1);
        end
        interpolatedPoints(:,(i-1)*(numSamplePoints+1)+1:i*(numSamplePoints+1)) = samplePoints;
    end
    interpolatedLane{iota} = interpolatedPoints;
end


%% B-spline RTS smoothing

numLane = length(controlPointSeqsPostProcessed);
controlPointsSeqsSmoothed = struct('mean',[],'cov',[]);
ii = 1;
for i = 1:numLane
%  throw away very short bsplines
% also throw away points with large cov
    if std(controlPointSeqsPostProcessed{i}.mean(1,:))>1 || std(controlPointSeqsPostProcessed{i}.mean(2,:))>1
        controlPointsSeqsSmoothed(ii).mean = controlPointSeqsPostProcessed{i}.mean;
        controlPointsSeqsSmoothed(ii).cov = controlPointSeqsPostProcessed{i}.covariance;

        ii = ii+1;
    end
end

numLane = length(controlPointsSeqsSmoothed);
for i = 1:numLane
    stateSequence = controlPointsSeqsSmoothed(i).mean;
    covSequence = controlPointsSeqsSmoothed(i).cov;
    sequenceLength = size(stateSequence,2);
    smoothedStateSequence = zeros(size(stateSequence));
    smoothedCovSequence = zeros(size(covSequence));
    smoothedStateSequence(:,end) = stateSequence(:,end);
    smoothedCovSequence(:,:,end) = covSequence(:,:,end);
    for k = sequenceLength-1:-1:1
        % Predict next state
        x_pred = parameters.transitionMatrix*stateSequence(:,k);
        P_pred = parameters.transitionMatrix*covSequence(:,:,k)*parameters.transitionMatrix'+parameters.motionNoiseCovariance+0.01*eye(stateDim*numControlPoints);

        % Compute smoothing gain
        G = covSequence(:,:,k)*parameters.transitionMatrix'/P_pred;

        % Smooth
        smoothedStateSequence(:,k) = stateSequence(:,k)+G*(smoothedStateSequence(:,k+1)-x_pred);
        smoothedCovSequence(:,:,k) = covSequence(:,:,k)+G*(smoothedCovSequence(:,:,k+1)-P_pred)*G';
    end
    controlPointsSeqsSmoothed(i).mean = smoothedStateSequence;
    controlPointsSeqsSmoothed(i).cov = smoothedCovSequence;
end

controlPointsSmoothed = struct('mean',[],'cov',[]);
for i = 1:numLane
    firstControlPoints = reshape(controlPointsSeqsSmoothed(i).mean(:,1),[stateDim,numControlPoints]);
    controlPointsSmoothed(i).mean = [firstControlPoints controlPointsSeqsSmoothed(i).mean(end-stateDim+1:end,2:end)];

    firstControlPointsCov = controlPointsSeqsSmoothed(i).cov(:,:,1);
    controlPointsSmoothed(i).cov = firstControlPointsCov(1:stateDim,1:stateDim);
    for j = 2:numControlPoints
        controlPointsSmoothed(i).cov = cat(3,controlPointsSmoothed(i).cov,firstControlPointsCov((j-1)*stateDim+1:j*stateDim,(j-1)*stateDim+1:j*stateDim));
    end
    for j = 2:size(controlPointsSeqsSmoothed(i).cov,3)
        controlPointsSmoothed(i).cov = cat(3,controlPointsSmoothed(i).cov,controlPointsSeqsSmoothed(i).cov(end-stateDim+1:end,end-stateDim+1:end,j));
    end
end

numLane = length(controlPointsSmoothed);
interpolatedLane = cell(numLane,1);
for iota = 1:numLane
    controlPoints = controlPointsSmoothed(iota).mean;
    controlPoints = [controlPoints(:,1) controlPoints controlPoints(:,end)];
    %interpolatedPoints = zeros(stateDim, numSamplePoints*(size(controlPoints,2)-(numControlPoints-1)));
    interpolatedPoints = zeros(stateDim, (numSamplePoints+1)*(size(controlPoints,2)-(numControlPoints-1)));
    
    for i = 1:size(controlPoints,2)-(numControlPoints-1)
        samplePoints = zeros(stateDim, numSamplePoints+1);
        for j = 1:numSamplePoints+1
            samplePoints(:,j) = parameters.observationMatrix((j-1)/numSamplePoints*parameters.timeInterval,0)* ...
                reshape(controlPoints(:,1+(i-1):numControlPoints+(i-1)),stateDim*numControlPoints,1);
        end
        
        interpolatedPoints(:,(i-1)*(numSamplePoints+1)+1:i*(numSamplePoints+1)) = samplePoints;
    end
    interpolatedLane{iota} = interpolatedPoints;
end






if flag_plot
fig = figure('Color', [1 1 1]);
grid on
hold on

defaultPosition = get(fig, 'Position');
newWidth = defaultPosition(3)*2;
newHeight = defaultPosition(4)*2;
set(fig, 'Position', [defaultPosition(1), defaultPosition(2), newWidth, newHeight]);

plot(pose_data.eastNorthUp_interpolated(1,startTimeStep:timeStep),pose_data.eastNorthUp_interpolated(2,startTimeStep:timeStep),'k--','LineWidth',2)
for i = startTimeStep:timeStep
    if ~isempty(detections{i})
        plot(detections{i}(1,:),detections{i}(2,:),'b.')
    end
end

for iota = 1:length(interpolatedLane)
    interpolatedPoints = interpolatedLane{iota};
    if ~isempty(interpolatedPoints)
        plot(interpolatedPoints(1,:),interpolatedPoints(2,:),'r','LineWidth',3)
    end
end


axis equal

xlabel('x (m)',Interpreter='latex')
ylabel('y (m)',Interpreter='latex')

set(gca, 'DefaultTextInterpreter', 'latex', 'TickLabelInterpreter', 'latex', 'FontSize', 14);

title('B-spline vs detections')

end

%% convert ENU to wgs84
trueVehiclePoseWGS = zeros(3,totalTimeStep);
for timeStep = 1:totalTimeStep
        [trueVehiclePoseWGS(1,timeStep),trueVehiclePoseWGS(2,timeStep),trueVehiclePoseWGS(3,timeStep)] = ...
            enu2geodetic(pose_data.eastNorthUp_interpolated(1,timeStep),...
            pose_data.eastNorthUp_interpolated(2,timeStep),...
            pose_data.eastNorthUp_interpolated(3,timeStep),...
            ROI_center(1),ROI_center(2),0,wgs84Ellipsoid);
 
end

numLane = length(interpolatedLane);
interpolatedLaneWGS = cell(numLane,1);
for i = 1:numLane
    laneLength = size(interpolatedLane{i},2);
    interpolatedLaneWGS{i} = zeros(3,laneLength);
    for j = 1:laneLength
        [interpolatedLaneWGS{i}(1,j),interpolatedLaneWGS{i}(2,j),interpolatedLaneWGS{i}(3,j)] = ...
            enu2geodetic(interpolatedLane{i}(1,j),...
            interpolatedLane{i}(2,j),...
            interpolatedLane{i}(3,j),...
            ROI_center(1),ROI_center(2),0,wgs84Ellipsoid);
    end
end




end