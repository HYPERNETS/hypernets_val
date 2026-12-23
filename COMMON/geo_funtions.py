import __init__,os
from shapely.geometry import Point
from shapely.geometry import Polygon
import zipfile as zp
import numpy as np
from OPTIONS.OptionsManager import OptionsManager

class CHECK_GEO:
    def __init__(self):
        self.polygon_image = None
        self.coords_image = None
        self.lat_array = None
        self.lon_array = None

    def set_lat_lon_array(self,lat_array,lon_array):
        self.lat_array = lat_array
        self.lon_array = lon_array

    def find_row_column_from_lat_lon(self,in_situ_lat,in_situ_lon):
        if self.lat_array is None or self.lon_array is None:
            return -1,-1
        else:
            dist_squared = (self.lat_array - in_situ_lat) ** 2 + (self.lon_array - in_situ_lon) ** 2
            r, c = np.unravel_index(np.argmin(dist_squared),self.lon_array.shape)
            return r,c

    def check_rc_window(self,r,c,size_box):
        if self.lat_array is None or self.lon_array is None:
            return -1
        start_idx_y = (r - int(size_box / 2))
        stop_idx_y = (r + int(size_box / 2) + 1)
        start_idx_x = (c - int(size_box / 2))
        stop_idx_x = (c + int(size_box / 2) + 1)
        if start_idx_y < 0 or start_idx_x < 0 or stop_idx_y >= self.lat_array.shape[0] or stop_idx_x >= self.lat_array.shape[1]:
            return 0
        return 1

    def check_zip_file(self,prod_path):
        valid = True
        try:
            zprod = zp.ZipFile(prod_path,'r')
            zprod.close()
        except:
            valid = False
        return valid

    def start_polygon_image_from_zip_manifest_file(self, prod_path):
        with zp.ZipFile(prod_path, 'r') as zprod:
            fname = prod_path.split('/')[-1][0:-4]
            if not fname.endswith('SEN3'):
                fname = fname + '.SEN3'
            geoname = os.path.join(fname, 'xfdumanifest.xml')
            if geoname in zprod.namelist():
                gc = zprod.open(geoname)
                for line in gc:
                    line_str = line.decode().strip()
                    if line_str.startswith('<gml:posList>'):
                        clist = line_str[len('<gml:posList>'):line_str.index('</gml:posList>')].split()
                        coords = []
                        for i in range(0, len(clist), 2):
                            coord_here = (float(clist[i + 1]), float(clist[i]))
                            coords.append(coord_here)
                        self.coords_image = coords
                        self.polygon_image = Polygon(coords)  # create polygon
                gc.close()

    def start_polygon_from_prod_manifest_file(self, prod_path):
        if os.path.exists(prod_path) and os.path.isdir(prod_path):
            geoname = os.path.join(prod_path, 'xfdumanifest.xml')
            if os.path.exists(geoname):
                gc = open(geoname)
                for line in gc:
                    line_str = line.strip()
                    if line_str.startswith('<gml:posList>'):
                        clist = line_str[len('<gml:posList>'):line_str.index('</gml:posList>')].split()
                        coords = []
                        for i in range(0, len(clist), 2):
                            coord_here = (float(clist[i + 1]), float(clist[i]))
                            coords.append(coord_here)
                        self.polygon_image = Polygon(coords)  # create polygon
                        self.coords_image = coords
                gc.close()

    def get_geo_limits(self):
        if self.polygon_image is None:
            return None

    def check_point(self, point_site):
        if not isinstance(point_site, Point):
            return -1
        if point_site.within(self.polygon_image):
            flag_location = 1
        else:
            flag_location = 0
        return flag_location

    def check_point_lat_lon(self, lat_point, lon_point):
        point_site = Point(lon_point, lat_point)
        return self.check_point(point_site)

    def check_polygon(self, polygon_area):
        if not isinstance(polygon_area, Polygon):
            return -1
        if self.polygon_image is None:
            return -1
        if self.polygon_image.intersects(polygon_area):
            flag_location = 1
        else:
            flag_location = 0
        return flag_location

    def check_geo_area(self, south, north, west, east):
        point_list = [Point(west, south), Point(west, north), Point(east, north), Point(east, south),
                      Point(west, south)]
        polygon_area = Polygon([[p.x, p.y] for p in point_list])
        return self.check_polygon(polygon_area)


def get_site_location(site_name):
    file_sites = os.path.join(__init__.code_home,'OPTIONS/default_sites.ini')
    om = OptionsManager(file_sites, None)
    if not om.is_valid():
        return None
    site_refs_list = om.get_section_list(None)

    site_name_ref  = None
    if site_name not in site_refs_list:
        for site_o in site_refs_list:
            names = om.get_option(site_o,'Names',None,None,'strlist')
            if names is not None and site_name not in names:
                site_name_ref = site_o
                break
    else:
        site_name_ref = site_name

    if site_name_ref is not None:
        latP = om.get_option(site_name_ref,'Latitude',None,None,'float')
        lonP = om.get_option(site_name_ref,'Longitude',None,None,'float')
        return latP,lonP
    else:
        return [None,None]

    return None, None

def get_utm_zone(latitude,longitude):
    #from pyproj import CRS
    #longitude = -8.85
    #latitude = 42.59
    # Determine the UTM zone number
    zone_number = int((longitude + 180) / 6) + 1
    ZONE_LETTERS = "CDEFGHJKLMNPQRSTUVWXX"
    zone_letter = ZONE_LETTERS[int(latitude + 80) >> 3]
    # Determine the hemisphere
    #hemisphere = 'north' if latitude >= 0 else 'south'
    #utm_crs = CRS.from_dict({'proj': 'utm', 'zone': zone_number, 'south': hemisphere == 'south'})
    return f'{zone_number}{zone_letter}'

def get_geo_info(size_box,insitu_lat, insitu_lon, lat, lon):
    contain_flag = 0
    limits = None
    rc = None
    if contain_location(lat, lon, insitu_lat, insitu_lon) == 1:
        if lat.ndim == 1 and lon.ndim == 1:
            r = np.argmin(np.abs(lat.astype(np.float64) - insitu_lat))
            c = np.argmin(np.abs(lon.astype(np.float64) - insitu_lon))
        else:
            r, c = find_row_column_from_lat_lon(lat.astype(np.float64), lon.astype(np.float64), insitu_lat, insitu_lon)


        start_idx_x = (c - int(size_box / 2))  # lon
        stop_idx_x = (c + int(size_box / 2) + 1)  # lon
        start_idx_y = (r - int(size_box / 2))  # lat
        stop_idx_y = (r + int(size_box / 2) + 1)  # lat

        if lat.ndim == 1 and lon.ndim == 1:
            if start_idx_y >= 0 and (stop_idx_y + 1) < lat.shape[0] and start_idx_x >= 0 and (stop_idx_x + 1) < \
                    lon.shape[0]:
                contain_flag = 1
        else:
            if start_idx_y >= 0 and (stop_idx_y + 1) < lat.shape[0] and start_idx_x >= 0 and (stop_idx_x + 1) < \
                    lat.shape[1]:
                contain_flag = 1
        if contain_flag == 1:
            limits = [start_idx_y, stop_idx_y, start_idx_x, stop_idx_x]
            rc = [r, c]


    return limits, rc

def convert_dms_to_decimal(DD, MM, SS, cardinal):
    D = DD + (MM / 60) + (SS / 3600)
    if (cardinal == 'S') or (cardinal == 'W'):
        D = -D
    return D

def contain_location(lat, lon, in_situ_lat, in_situ_lon):
    if lat.min() <= in_situ_lat <= lat.max() and lon.min() <= in_situ_lon <= lon.max():
        contain_flag = 1
    else:
        contain_flag = 0

    return contain_flag

def find_row_column_from_lat_lon(lat, lon, lat0, lon0):
    # % closest squared distance
    # % lat and lon are arrays of MxN
    # % lat0 and lon0 is the coordinates of one point
    if contain_location(lat, lon, lat0, lon0):
        dist_squared = (lat - lat0) ** 2 + (lon - lon0) ** 2
        r, c = np.unravel_index(np.argmin(dist_squared),
                                lon.shape)  # index to the closest in the latitude and longitude arrays
    else:
        print('Warning: Location not contained in the file!!!')
        r = np.nan
        c = np.nan
    return r, c
