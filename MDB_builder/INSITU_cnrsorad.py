

class INSITU_CNR_SORAD:

    def __init__(self, insitu_options, verbose):
        self.fixed_site = False
        self.insitu_type = 'CNR_SORAD'
        self.verbose = verbose
        self.insitu_options = insitu_options
        self.site = self.insitu_options['site']
        self.file_list = {}
        self.date_list = []
        self.start_date = None
        self.end_date = None
        self.date_list_check = None
        #self.non_spectral_vars = None

    def prepare_data(self):
        if not self.check_data():
            return False
        file_csv = self.insitu_options['path_csv']
        col_date, col_time, col_lat, col_lon, format_date, format_time, col_sep = self.get_csv_options()
        df = pd.read_csv(file_csv, sep=col_sep)
        only_date_array, time_list = self.get_date_list_from_dataframe(df, col_date, format_date, col_time, format_time)
        if len(only_date_array)==0:
            print(f'[ERROR] No valid dates retrieved from the CSV file.')
            return False
        only_date_array_unique = np.unique(only_date_array).tolist()
        if len(only_date_array_unique) == 0:
            print(f'[ERROR] No valid dates retrieved from the CSV file.')
            return False
        for date_ts in only_date_array_unique:
            self.file_list[date_ts] = file_csv
            self.date_list.append(dt.strptime(date_ts,'%Y-%m-%d'))
        if len(self.date_list)==0:
            print(f'[ERROR] No valid dates were retrieved from CSV files')
            return False
        self.date_list.sort()
        return True