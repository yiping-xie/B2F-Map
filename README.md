
<p align="center">
    <!-- project badges -->
    <a href="https://research.zenseact.com/publications/B2F-Map/">
        <img src="https://img.shields.io/badge/Project Page-ffa"/></a>
    <!-- paper badges -->
    <a href="https://arxiv.org/abs/2603.01673">
        <img src='https://img.shields.io/badge/arXiv-Page-aff'>
    </a>
</p>

<div align="center">
<h4 style="font-size:1.5em;">
B$^2$F-Map: Crowd-sourced Mapping with Bayesian B-spline Fusion
</h4>
</div>

<div align="center">
<picture>
    <img alt="top figure" src="docs/imgs/system_overview.png" width="120%">
</picture>
</div>

</div>

# Overview
This is the official repository for _B$^2$F-Map: Crowd-sourced Mapping with Bayesian B-spline Fusion_, which is accepted by ICRA 2026.
It includes MATLAB implementations for:

- On-vehicle 3D lane-marking mapping from a monocular front camera

<div align="center">
<picture>
    <img alt="top figure" src="docs/imgs/multilanetracking1.gif" width="100%">
</picture>
</div>

- Bayesian B-spline fusion of multiple trips
<div align="center">
<picture>
    <img alt="top figure" src="docs/imgs/illustration_before_after_optimization_fusion.png" width="100%">
</picture>
</div>


The on-vehicle localization and on-cloud localization components rely on in-house software and are not included.

# Repository at a glance

- `*.m`: MATLAB implementation for lane line tracking and fusion (represented by B-splines)
- `Data/`: 16 collected real-world logs (8 per area)
- `Results/`: output maps from single-trip tracking and multi-trip fusion
- `utils/`: Python utilities for GeoJSON and GPS processing
- `plot_gt_map.py`: helper script to show the ground-truth HD map

# Quickstart

## 1) Requirements

- MATLAB (any recent version, we use R2024a)
- Optional: Python 3.x for utility scripts (see `requirements.txt`)

If you plan to use the Python helpers:

```bash
pip install -r requirements.txt
```

## 2) Dataset

The dataset lives in `Data/` and contains 16 logs from two areas (8 logs each). Data was collected with Zenseact test vehicles in Gothenburg (area1) and [AstaZero](https://astazero.ri.se/en/tracks-facilities/rural-road/) (area2), Sweden.

Each `.mat` file includes:

- `OXTS`: ego pose (ENU) from OXTS (treated as ground-truth pose)
    - `OXTS.egoPose`: SE3 pose, 4x4xN
- `GNSS_Fusion`: ego pose (ENU) from fused GNSS/IMU/VO
    - `GNSS_Fusion.egoPose`: SE3 pose, 4x4xN
- `extrinsic_matrix`: 4x4 extrinsic matrix
- `detections_in_ego`: lane marking detections (ENU) in ego frame
    - per frame: `x_enu, y_enu, z_enu, cluster_id, single/double line, type, color, std`, 8xM
    - `cluster_id` from DBSCAN (may include noise)
    - `single/double line`: 0 unknown, 1 single, 2 double
    - `type`: 0 unknown, 1 solid, 2 dashed, 3 attention
    - `color`: 0 unknown, 1 white, 2 yellow, 3 other

All streams are synchronized to ~15 Hz.

Expected data layout:

```text
B2F-Map
├── Data
│   ├── gt_map
│   │   └── area2_lane_markings.geojson
│   ├── area1_B2F_map_data_0001.mat
│   ├── area1_B2F_map_data_0002.mat
│   ├── ...
│   ├── area2_B2F_map_data_0001.mat
└── Results
```

For AstaZero area, we include a ground-truth HD map (lane markings) in GeoJSON format: `Data/gt_map/area2_lane_markings.geojson` (provided by [RISE](https://astazero.ri.se)).

Although this repo does not provide camera images, you can pair the provided HD map with the public [VAMLAV-dataset](https://www.ai.se/en/ai-labs/technology-infrastructure/datasets/vamlav-dataset) (camera, LiDAR, GNSS, vehicle data from Asta Zero).

## 3) Run the mapping demo

### On-vehicle mapping (single trip)

```matlab
areaID = 1; % highway, Gothenburg
dataIDs = [1, 2];

for dataID = dataIDs
    % load input data
    load(sprintf("Data/area%d_B2F_map_data_000%d.mat", areaID, dataID))

    % run mapping/tracking
    [controlPointsSmoothed, interpolatedLane, trueVehiclePoseWGS, interpolatedLaneWGS] = ...
        multiExtendedLaneTracking_from_data_func(OXTS, detections_in_ego, true);

    % save the single-trip map 
    save(sprintf("Results/area%d_B2F_map_results_oxts_000%d.mat", areaID, dataID), ...
        "controlPointsSmoothed", "interpolatedLane", "trueVehiclePoseWGS", "interpolatedLaneWGS");
end
```

### Bayesian B-spline fusion (multi-trip)

```matlab
minimumLaneDist = 1.0; % m
BsplineFusion_func(areaID, dataIDs, minimumLaneDist, true)
```

Outputs are written to `Results/` as `.mat` files with fused B-spline control points and interpolated lanes.

# Roadmap

- [x] Release code
- [x] Release data
- [ ] Compare to [MonoLaneMapping](https://github.com/HKUST-Aerial-Robotics/MonoLaneMapping)

## Citation
If you find this work useful in your research, please consider citing:

```bibtex
@inproceedings{xie2025b2fmap,
  title={B$^2$F-Map: Crowd-sourced Mapping with Bayesian B-spline Fusion},
  author={Yiping Xie, Yuxuan Xia, Erik Stenborg, Junsheng Fu, Axel Beauvisage, Gabriel E.  Garcia, Tianyu Wu and Gustaf Hendeby},
  booktitle={2026 IEEE International Conference on Robotics and Automation (ICRA)},
  year={2026}
}
