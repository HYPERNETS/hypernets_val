import os, sys
common_dir = os.path.dirname(os.path.abspath(__file__))
code_home = os.path.dirname(common_dir)
if code_home not in sys.path:
    print(f'[INFO][COMMON][__init__] Adding code home {code_home}')
    sys.path.append(code_home)