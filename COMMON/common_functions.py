#!/usr/bin/env python3
# coding: utf-8
"""
Created on Thu Sep 19 12:00:01 2019
common functions
@author: javier.concha
"""
"""
This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
"""
import numpy as np
import os
from netCDF4 import Dataset
from datetime import datetime as dt
from datetime import  timedelta


# %%
def get_lat_lon_ins(station_name):
    if station_name == 'Galata_Platform':  # Black Sea
        Latitude = 43.044624
        Longitude = 28.193190
    elif station_name == 'Gustav_Dalen_Tower':  # Baltic Sea
        Latitude = 58.594170
        Longitude = 17.466830
    elif station_name == 'Helsinki_Lighthouse':  # Baltic Sea
        Latitude = 59.948970
        Longitude = 24.926360
    elif station_name == 'Irbe_Lighthouse': # Baltic Sea
        Latitude = 57.750920
        Longitude = 21.72297
    elif station_name == 'Lake_Erie':
        Latitude = 41.825600
        Longitude = -83.193600
    elif station_name == 'LISCO':
        Latitude = 40.954517
        Longitude = -73.341767
    elif station_name == 'Palgrunden':
        Latitude = 58.755333
        Longitude = 13.151500
    elif station_name == 'Thornton_C-power':
        Latitude = 51.532500
        Longitude = 2.955278
    elif station_name == 'USC_SEAPRISM':
        Latitude = 33.563710
        Longitude = -118.117820
    elif station_name == 'USC_SEAPRISM_2':
        Latitude = 33.563710
        Longitude = -118.117820
    elif station_name == 'Venise' or station_name == 'Venise_PANTHYR' or station_name == 'VEIT':  # Adriatic Sea
        Latitude = 45.313900
        Longitude = 12.508300
    elif station_name == 'WaveCIS_Site_CSI_6':
        Latitude = 28.866667
        Longitude = -90.483333
    elif station_name == 'Gloria':  # Black Sea
        Latitude = 44.599970
        Longitude = 29.359670
    elif station_name == 'Berre' or station_name == 'BEFR':  # Adriatic Sea
        Latitude = 43.4484
        Longitude = 5.1012
    elif station_name == 'RdP-EsNM':
        Latitude = -34.818
        Longitude = -57.8959
    else:
        Latitude = None
        Longitude = None
        print('ERROR: station not found: ' + station_name)
    return Latitude, Longitude


# %    root mean squared error
def rmse(predictions, targets):
    return np.sqrt(((np.asarray(predictions) - np.asarray(targets)) ** 2).mean())


# %% Get FO from Thuiller
def get_F0(wl):
    path_to_file = os.path.join('..', 'COMMON', 'Thuillier_F0.nc')
    nc_f0 = Dataset(path_to_file, 'r')
    Wavelength = nc_f0.variables['Wavelength'][:]
    F0 = nc_f0.variables['F0'][:]
    F0_val = np.interp(wl, Wavelength, F0)
    return F0_val


# def convert_DMS_to_decimal(DD, MM, SS, cardinal):
#     D = DD + (MM / 60) + (SS / 3600)
#     if (cardinal == 'S') or (cardinal == 'W'):
#         D = -D
#     return D


# def contain_location(lat, lon, in_situ_lat, in_situ_lon):
#     if in_situ_lat >= lat.min() and in_situ_lat <= lat.max() and in_situ_lon >= lon.min() and in_situ_lon <= lon.max():
#         contain_flag = 1
#     else:
#         contain_flag = 0
#
#     return contain_flag


# def find_row_column_from_lat_lon(lat, lon, lat0, lon0):
#     # % closest squared distance
#     # % lat and lon are arrays of MxN
#     # % lat0 and lon0 is the coordinates of one point
#     if contain_location(lat, lon, lat0, lon0):
#         dist_squared = (lat - lat0) ** 2 + (lon - lon0) ** 2
#         r, c = np.unravel_index(np.argmin(dist_squared),
#                                 lon.shape)  # index to the closest in the latitude and longitude arrays
#     else:
#         print('Warning: Location not contained in the file!!!')
#         r = np.nan
#         c = np.nan
#     return r, c


def get_sites_from_file(file_sites, site_list, region_list, path_out):
    in_situ_sites = {}
    if not os.path.exists(file_sites):
        return in_situ_sites
    sites_info = config_reader(file_sites)

    for site in sites_info.sections():
        if sites_info[site]['make_MU'] != 'T':
            continue
        region = sites_info[site]['Region']
        if site_list is not None and site not in site_list:
            continue
        if region_list is not None and region not in region_list:
            continue

        path_out_site = path_out
        if path_out.find(site) == -1:
            path_out_site = os.path.join(path_out, site)
        in_situ_sites[site] = {
            'latitude': sites_info[site]['Latitude'],
            'longitude': sites_info[site]['Longitude'],
            'path_out': path_out_site
        }
    return in_situ_sites


def get_sites_from_list(list_sites, path_out):
    in_situ_sites = {}
    for site in list_sites:
        lat, long = get_lat_lon_ins(site)
        if lat is not None and long is not None:
            path_out_site = path_out
            if path_out.find(site) == -1:
                path_out_site = os.path.join(path_out, site)
            in_situ_sites[site] = {
                'latitude': lat,
                'longitude': long,
                'path_out': path_out_site
            }
    return in_situ_sites


# def extract_box(granule, r, c, size_box):
#     offset = int(size_box / 2)
#     extract = granule[r - offset:r + offset + 1, c - offset:c + offset + 1]
#     return extract
#
#
# def doy_from_YYYYMMDD(date):
#     adate = datetime.datetime.strptime(date, "%Y%m%d")
#     day_of_year = adate.timetuple().tm_yday
#     return day_of_year


def get_date_list_from_start_end_date(date_start, date_end):
    date_list = []
    work_date = date_start
    while work_date <= date_end:
        date_list.append(work_date)
        work_date = work_date + timedelta(hours=24)
    return date_list

def get_date_list_from_dataframe(df,col_date,format_date,col_time,format_time):
    date_array_ts = df[col_date]
    time_array_ts = None
    if col_time is not None:
        format_datetime = f'{format_date}T{format_time}'
        time_array_ts = df[col_time]
    else:
        format_datetime = format_date
    only_date_array = []
    time_list = []
    for idx,xd in enumerate(date_array_ts):
        x = f'{xd}T{time_array_ts[idx]}' if time_array_ts is not None else xd
        try:
            time_here = dt.strptime(x, format_datetime)
            time_list.append(time_here)
            only_date_array.append(time_here.strftime('%Y-%m-%d'))
        except ValueError as ex:
            print(f'[WARNING] {x} could not be parsed with format {format_datetime}. Exception: {ex}')
            continue

    return only_date_array, time_list

def get_date_list_from_file(file_list, dt_start=None, dt_end=None):
    if not os.path.exists(file_list):
        return None
    date_list = []
    f1 = open(file_list, 'r')
    dt_start_real = None
    dt_end_real = None
    for line in f1:
        dateherestr = line.strip()
        try:
            datehere =dt.strptime(dateherestr, '%Y-%m-%d')
            add_date = True
            if dt_start is not None and datehere < dt_start:
                add_date = False
            if dt_end is not None and datehere > dt_end:
                add_date = False
            if add_date:
                date_list.append(datehere)
                if dt_start_real is None:
                    dt_start_real = datehere
                    dt_end_real = datehere
                else:
                    if datehere < dt_start_real:
                        dt_start_real = datehere
                    if datehere > dt_end_real:
                        dt_end_real = datehere
        except ValueError:
            pass
    f1.close()
    if len(date_list) == 0:
        return None
    return date_list, dt_start_real, dt_end_real


def create_dir(path):
    try:
        os.makedirs(path, exist_ok=True)
        return path
    except OSError:
        return None

def get_path(path,create_if_not_exist=False):
    if os.path.isdir(path):
        return path
    else:
        if create_if_not_exist:
            return create_dir(path)
        else:
            return None

def get_input_path(path):
    return get_path(path,create_if_not_exist=False)

def get_output_path(path):
    return get_path(path, create_if_not_exist=True)


    # if os.path.isdir(path):
    #     return path
    # try:
    #     os.mkdir(path)
    #     return path
    # except:
    #     return None

##manage default organizatioins
def get_path_organization(org):
    org_defaults = {
        'YYYYjjj': '%Y/%j',
        'YYYYmmdd': '%Y/%m/%d',
        'YYYYmm': '%Y/%m',
        'YYYY': '%Y'
    }
    if org in org_defaults:
        return org_defaults[org]
    else:
        return org

def get_path_date(path_base,org,date_here,createIfNotExist):
    if org is None:
        path_date = path_base
    else:
        org = get_path_organization(org)
        try:
            path_date = os.path.join(path_base,date_here.strftime(org))
        except Exception as ex:
            print(f'[WARNING] Path date for date {date_here.strftime("%Y-%m-%d")} could not be parsed using {org} organization. Exception: {ex}')
            return None


    if not os.path.isdir(path_date):
        if not createIfNotExist:
            print(f'[WARNING] Path date {path_date} does not exist or is not a valid directory')
            return None
        else:
            try:
                os.makedirs(path_date,exist_ok=True)
            except OSError as ex:
                print(f'[WARNING] Path date {path_expected} does not exist and could not be created. Please review permissions. Exception: {ex}')
            # path_expected  = path_date
            # path_date = path_base
            # for time_ref in org.split('/'):
            #     path_date = os.path.join(path_date,date_here.strftime(time_ref))
            #     path_date = create_dir(path_date)
            #     if path_date is None:
            #         print(f'[WARNING] Path date {path_expected} does not exist and could not be created. Please review permissions')
            #         break
    return path_date


def get_mdb_output_path(input_path,index = 0,allow_overwrite = False):
    output_folder = os.path.dirname(input_path)
    input_name = os.path.basename(input_path)
    output_path = None
    if input_name.startswith('MDB_') and input_name.endswith('.nc'):
        if index <=0:
            index = 1
            path_exist = True
            while path_exist:
                output_name = f'MDBr_{input_name[4:-3]}_{index}.nc'
                output_path = os.path.join(output_folder, output_name)
                path_exist = os.path.exists(output_path)
                index = index + 1
        else:
            output_name = f'MDBr_{input_name[4:-3]}_{index}.nc'
            output_path = os.path.join(output_folder, output_name)
            if os.path.exists(output_path) and not allow_overwrite:
                print(f'[ERROR] MDB output path already exists!. To allow overwrite of the file, use the --allow_overwrite option')
                return None

    if output_path is None:
        print(f'[ERROR] MDB path should start with MDB_ and end with .nc. Please rename the file and try again')

    return output_path

def get_filter_list(options_config, prefix, key_values = None):
    if key_values is None:
        from QC_OPTIONS import QC_OPTIONS
        qc_options_general = QC_OPTIONS(None,False)
        retrieve_options,required = qc_options_general.gmanager.get_retrieve_options('QC_SAT')
        key_values = retrieve_options[prefix]['key_values']

    default_dict = {key:key_values[key]['default'] for key in key_values}
    index = 0
    exist_filter = True
    filter_list = []
    while exist_filter:
        key_filter = f'{prefix}{index}'
        exist_filter =  key_filter in options_config
        if exist_filter:
            dict_here = default_dict.copy()
            dict_here.update(options_config[key_filter])
            invalid_keys = options_config[key_filter].keys() - default_dict.keys()
            filter_list.append(dict_here)
            if len(invalid_keys)>0:
                print(f'[WARNING] The following {len(invalid_keys)}  keys in configuration file for {key_filter} are not valid:')
                print(f'[WARNING] --> {list(invalid_keys)}')
                print(f'[WARNING] --> valid expected keys: {list(default_dict.keys())}')

        index = index+1
    return filter_list


def concatenate_csv(file_list,file_out,remove_files):
    import pandas as pd
    objs = []
    for file in file_list:
        objs.append(pd.read_csv(file,sep=';'))
        if remove_files:
            try:
                os.remove(file)
            except:
                pass
    df = pd.concat(objs)
    df.to_csv(file_out,sep=';',index=False)

def check_ninsitu_real(self,extract_info):
    if not 'insitu_indices' in extract_info or extract_info['insitu_indices'] is None:
        print(f'[ERROR] insitu_indices is required in the extract info')
        return -1
    ninsitu_real = len(extract_info['insitu_indices'])
    if not 'insitu_lat' in extract_info or extract_info['insitu_lat'] is None:
        print(f'[ERROR] insitu_lat is required in the extract info')
        return -1
    if not 'insitu_lon' in extract_info or extract_info['insitu_lon'] is None:
        print(f'[ERROR] insitu_lon is required in the extract info')
        return -1
    if not 'insitu_time' in extract_info or extract_info['insitu_time'] is None:
        print(f'[ERROR] insitu_time is required in the extract info')
        return -1
    if not 'time_diff' in extract_info or extract_info['time_diff'] is None:
        print(f'[ERROR] time_diff is required in the extract info')
        return -1

    if len(extract_info['insitu_lat'])<ninsitu_real:
        print(f'[ERROR] Discrepancy in the number of in situ data points between insitu_lat {len(extract_info["insitu_lat"])} and insitu_indices {ninsitu_real}')
        return -1
    if len(extract_info['insitu_lon'])<ninsitu_real:
        print(f'[ERROR] Discrepancy in the number of in situ data points between insitu_lat {len(extract_info["insitu_lon"])} and insitu_indices {ninsitu_real}')
        return -1
    if len(extract_info['insitu_time'])<ninsitu_real:
        print(f'[ERROR] Discrepancy in the number of in situ data points between insitu_lat {len(extract_info["insitu_time"])} and insitu_indices {ninsitu_real}')
        return -1
    if len(extract_info['time_diff'])<ninsitu_real:
        print(f'[ERROR] Discrepancy in the number of in situ data points between time_diff {len(extract_info["time_diff"])} and insitu_indices {ninsitu_real}')
        return -1

    if 'insitu_spatial_index' in extract_info and extract_info['insitu_spatial_index'] is not None and len(extract_info['insitu_spatial_index'])<ninsitu_real:
        print(f'[ERROR] Discrepancy in the number of in situ data points between insitu_spatial_index {len(extract_info["insitu_spatial_index"])}and insitu_indices {ninsitu_real}')
        return -1



    return ninsitu_real

def get_min_max_int_folders(input_path):
    min_v = None
    max_v = None
    if not os.path.isdir(input_path):
        return min_v,max_v
    for obj in os.listdir(input_path):
        if not os.path.isdir(os.path.join(input_path,obj)):
            continue
        try:
            val_int = int(obj)
        except ValueError:
            continue
        if min_v is None and max_v is None:
            min_v = val_int
            max_v = val_int
        else:
            if val_int<min_v:
                min_v = val_int
            if val_int>max_v:
                max_v = val_int
    return min_v,max_v



# %%
if __name__ == '__main__':
    print('[INFO] common_functions.py loaded!')
