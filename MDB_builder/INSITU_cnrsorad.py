import os

import numpy as np
from netCDF4 import Dataset
from datetime import datetime as dt


class INSITU_CNR_SORAD:

    def __init__(self, insitu_options, verbose):
        self.fixed_site = False
        self.insitu_type = 'CNR_SORAD'
        self.verbose = verbose
        self.insitu_options = insitu_options
        self.site = self.insitu_options['site']
        self.platform_id = self.insitu_options['platform_id']
        self.file_list = {}
        self.date_list = []
        self.start_date = None
        self.end_date = None
        self.date_list_check = None
        #self.non_spectral_vars = None


    def check_data(self):
        path_sorad = self.insitu_options['path_sorad']
        if path_sorad is None:
            print(f'[ERROR] No path sorad was provided.')
            return False
        if not os.path.isdir(path_sorad):
            printy(f'[ERROR] Path sorad {path_sorad} does not exist or is not a valid directory.')
            return False

        return True

    def get_ref_date(self, datehere):
        date_ts = datehere.strftime('%Y-%m-%d')
        file_nc = self.file_list[date_ts]
        name_ref = os.path.basename(file_nc)[:-3]
        return name_ref

    def prepare_data(self):
        if not self.check_data():
            return False
        path_sorad = self.insitu_options['path_sorad']
        for name in os.listdir(path_sorad):
            if not name.endswith('.nc') and not name.startswith('So-Rad'):
                continue
            platform_here = name.split('_')[1]
            date_ts_here = name[:-3].split('_')[2]
            if self.platform_id is None:
                self.platform_id = platform_here
            else:
                if self.platform_id!=platform_here:
                    continue
            try:
                date_here = dt.strptime(date_ts_here,'%Y%m%d')
            except ValueError as e:
                print(f'[ERROR] Date {date_ts_here} is not a valid date format.')
                continue
            self.date_list.append(date_here)
            self.file_list[date_here.strftime('%Y-%m-%d')] = os.path.join(path_sorad,name)

        if len(self.date_list)==0:
            print(f'[ERROR] No valid dates were retrieved from CNR So-Rad files. Please check platform_id')
            return False
        self.date_list.sort()
        return True

    def check_file_nc(self,file_nc):
        try:
            dset = Dataset(file_nc)
        except Exception as ex:
            print(f'[ERROR] File {file_nc} could not be read. Exception: {ex}')
            return [None]*3
        lat_var = self.insitu_options['lat_var']
        if not lat_var in dset.variables:
            print(f'[ERROR] Latitude variable {lat_var} is not available in file {file_nc}')
            return [None]*3
        lon_var = self.insitu_options['lon_var']
        if not lon_var in dset.variables:
            print(f'[ERROR] Longitude variable {lon_var} is not available in file {file_nc}')
            return [None] * 3
        time_var = self.insitu_options['time_var']
        if not time_var in dset.variables:
            print(f'[ERROR] Time variable {time_var} is not available in file {file_nc}')
            return [None] * 3

        spectral_vars = self.insitu_options['spectral_vars']
        for svar in spectral_vars:
            if not svar in dset.variables:
                print(f'[ERROR] Spectral variable {svar} is not available in file {file_nc}]')
                return [None] * 3

        geometry_var = self.insitu_options['geometry_var']
        if not geometry_var in dset.variables:
            print(f'[ERROR] Geometry variable {geometry_var} is not available in file {file_nc}]')
            return [None] * 3
        qc_var = self.insitu_options['qc_var']
        if not qc_var in dset.variables:
            print(f'[ERROR] QC variable {qc_var} is not available in file {file_nc}]')
            return [None] * 3
        wavelength_var = self.insitu_options['wavelength_var']
        if not wavelength_var in dset.variables:
            print(f'[ERROR] Wavelength variable {wavelength_var} is not available in file {file_nc}]')
            return [None] * 3
        lat_array = dset.variables[lat_var][:]
        lon_array = dset.variables[lon_var][:]
        time_array = dset.variables[time_var]

        dset.close()

        return lat_array,lon_array,time_array

    def get_metadata_date(self,datehere):
        date_ts = datehere.strftime('%Y-%m-%d')
        file_nc = self.file_list[date_ts]
        insitu_lat,insitu_lon,insitu_time = self.check_file_nc(file_nc)
        if insitu_lat is None or insitu_lon is None or insitu_time is None:
            print(f'[ERROR] Metadata could not be retrieved for {date_ts} in file {file_nc}')
            return [None]*4

        insitu_indices = np.argsort(insitu_time)
        insitu_time = insitu_time[insitu_indices]
        insitu_lat = insitu_lat[insitu_indices]
        insitu_lon = insitu_lon[insitu_indices]

        return insitu_time,insitu_lat,insitu_lon,insitu_indices