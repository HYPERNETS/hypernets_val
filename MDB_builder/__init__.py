import os, sys
mdb_builder_dir = os.path.dirname(os.path.abspath(__file__))
code_home = os.path.dirname(mdb_extract_dir)
sys.path.append(code_home)
print(f'[INFO][MDB_builder][__init__] Adding code home {code_home}')