import geojson
import numpy as np
from .gps_utils import GPS_utils


class Geojson_utils:
    def __init__(self, ROI_center, gt_hd_map_geojson_file):
        self.gps_utils = GPS_utils()
        self.gps_utils.setENUorigin(ROI_center[0], ROI_center[1], 0)
        self.utm_coordinates_all = []
        with open(gt_hd_map_geojson_file) as geojson_f:
            #<class 'geojson.feature.FeatureCollection'>
            geojson_data = geojson.load(geojson_f)
            # list of <class 'geojson.feature.Feature'>
            features = geojson_data['features']
            for feature in features:
                #dict
                properties = feature['properties']
                if "type" not in properties:
                # TODO? {'name': 'guardRail', 'width': 0.1, 'height': 0.3}
                    continue
                if "color" not in properties:
                    continue
                if properties['type'] == "curb":
                    continue
                geometry = feature['geometry']
                coordinates = geometry['coordinates']
                utm_coordinates = []
                for coordinate in coordinates:
                    # coordinate is a list of [lon, lat]
                    lon = coordinate[0]
                    lat = coordinate[1]
                    utm_coordinate = np.array(self.gps_utils.geo2enu(lat, lon, 0)).reshape(3,)
                    utm_coordinates.append(utm_coordinate[:2])
                utm_coordinates = np.array(utm_coordinates)
                self.utm_coordinates_all.append(utm_coordinates)
                
                pass
        self.gt_hdmap_all_lane_markers_in_utm_array_2d = np.vstack(self.utm_coordinates_all)