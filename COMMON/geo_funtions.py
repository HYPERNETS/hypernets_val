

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