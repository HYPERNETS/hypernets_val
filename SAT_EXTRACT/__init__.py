import os, sys
sat_extract_dir = os.path.dirname(os.path.abspath(__file__))
code_home = os.path.dirname(sat_extract_dir)
if code_home not in sys.path:
    sys.path.append(code_home)
    print(f'[INFO][SAT_EXTRACT][__init__] Adding code home {code_home}')

# mdb_builder_dir = os.path.join(code_home,'MDB_builder')
# options_dir = os.path.join(code_home,'OPTIONS')
# common_dir = os.path.join(code_home,'COMMON')
# sys.path.append(sat_extract_dir)
# sys.path.append(mdb_builder_dir)
# sys.path.append(options_dir)
# sys.path.append(common_dir)
# print(f'[INFO][__init__] Adding sat extract dir {sat_extract_dir}')
# print(f'[INFO][__init__] Adding mdb builder dir {mdb_builder_dir}')
# print(f'[INFO][__init__] Adding options dir {options_dir}')
# print(f'[INFO][__init__] Adding options dir {common_dir}')