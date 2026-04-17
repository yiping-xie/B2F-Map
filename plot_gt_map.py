import matplotlib.pyplot as plt
from utils.geojson_utils import Geojson_utils
from scipy.io import loadmat

areaID = 2 # astazero
dataID = 1

input_data = loadmat(f"Data/area{areaID}_B2F_map_data_000{dataID}.mat")
ROI_center = input_data["ROI_center"][0]

# GNSS_results_data = loadmat(f"Results/area{areaID}_B2F_map_results_gnss_000{dataID}.mat")
# interpolatedLane = GNSS_results_data["interpolatedLane"]
# GNSS_Fusion_eastNorthUp_interpolated = input_data["GNSS_Fusion"]["eastNorthUp_interpolated"][0][0].T

OXTS_eastNorthUp_interpolated = input_data["OXTS"]["eastNorthUp_interpolated"][0][0].T
OXTS_results_data = loadmat(f"Results/area{areaID}_B2F_map_results_oxts_000{dataID}.mat")
interpolatedLane_OXTS = OXTS_results_data["interpolatedLane"]

# we only provide GT HD map for area 2, rural roads of astazero: https://astazero.ri.se/en/tracks-facilities/rural-road/
gt_hd_map_geojson_file = "Data/gt_map/area2_lane_markings.geojson"

geojson_utils = Geojson_utils(ROI_center, gt_hd_map_geojson_file)
gt_hdmap_all_lane_markers_in_utm = geojson_utils.gt_hdmap_all_lane_markers_in_utm_array_2d


plt.figure(figsize=(10, 10))
plt.scatter(gt_hdmap_all_lane_markers_in_utm[:, 0], gt_hdmap_all_lane_markers_in_utm[:, 1], s=1, label="GT HD Map Lane Markers")
# for i, lane in enumerate(interpolatedLane):
#     lane = lane[0].T
#     plt.plot(lane[:, 0], lane[:, 1], label=f"Estimated Lane {i+1}", c="red")
for i, lane in enumerate(interpolatedLane_OXTS):
    lane = lane[0].T
    plt.plot(lane[:, 0], lane[:, 1], label=f"Estimated Lane OXTS {i+1}", c="blue")
# plt.plot(GNSS_Fusion_eastNorthUp_interpolated[:, 0], GNSS_Fusion_eastNorthUp_interpolated[:, 1], label="GNSS Trajectory", c="black")
plt.plot(OXTS_eastNorthUp_interpolated[:, 0], OXTS_eastNorthUp_interpolated[:, 1], label="OXTS Trajectory", c="green")
plt.title("HD Map in ENU Coordinates")
plt.xlabel("East (m)")
plt.ylabel("North (m)")
plt.axis("equal")
plt.grid()
plt.legend()
plt.show()