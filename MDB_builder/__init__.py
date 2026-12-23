import os, sys
mdb_builder_dir = os.path.dirname(os.path.abspath(__file__))
code_home = os.path.dirname(mdb_builder_dir)
if code_home not in sys.path:
    sys.path.append(code_home)
    print(f'[INFO][MDB_builder][__init__] Adding code home {code_home}')