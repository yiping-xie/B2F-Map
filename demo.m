%% 
 
clear; clc;
%for areaID = 1:2
areaID = 2;
dataIDs=[1,4];
% dataIDs = 1:8;
for dataID = dataIDs

    load(sprintf("Data/area%d_B2F_map_data_000%d.mat", areaID, dataID))

     [controlPointsSmoothed,interpolatedLane,trueVehiclePoseWGS,interpolatedLaneWGS]=multiExtendedLaneTracking_from_data_func(OXTS, detections_in_ego, true);
     save(sprintf("Results/area%d_B2F_map_results_oxts_000%d.mat", areaID, dataID), "controlPointsSmoothed", "interpolatedLane", "trueVehiclePoseWGS", "interpolatedLaneWGS");
     %[controlPointsSmoothed,interpolatedLane,trueVehiclePoseWGS,interpolatedLaneWGS] = multiExtendedLaneTracking_from_data_func(GNSS_Fusion, detections_GNSS, true);
    % save results
    %save(sprintf("Results/area%d_B2F_map_results_gnss_000%d.mat", areaID, dataID), "controlPointsSmoothed", "interpolatedLane", "trueVehiclePoseWGS", "interpolatedLaneWGS");
end

minimumLaneDist = 1.0;
BsplineFusion_func(areaID, dataIDs, minimumLaneDist, true)