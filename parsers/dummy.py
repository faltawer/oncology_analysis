import os
import warnings
from datetime import datetime

import numpy as np
import pandas as pd
import regex as re

from clinlib.database import Database
import subprocess

def parse_metadata(database: Database):
    script_path = './functions/simulations/simulate_dummy_database.py'
    try:
        subprocess.run(['python', script_path], check=True)
        print("Script executed successfully.")
    except subprocess.CalledProcessError as e:
        print(f"Error: {e}")


#     metadata = pd.read_excel(self.resources['metadata'], skiprows=range(self.skiprow_in_metadata_file),
#                              engine='openpyxl', dtype={'Patient': str, 'Group': str}).dropna(how='all', axis=0)

#     metadata.insert(loc=len(metadata.columns), column='Start', value=metadata['On study date'])
#     metadata.insert(loc=len(metadata.columns), column='End', value=metadata['Off study date'])

#     metadata = metadata.dropna(subset='Patient')

#     self.resources['metadata'] = os.path.join(self.path, 'metadata_nanosmart.xlsx')

#     metadata.to_excel(self.resources['metadata'], index=False, engine='openpyxl')
