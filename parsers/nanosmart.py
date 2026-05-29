import os
from datetime import datetime

import numpy as np
import pandas as pd


def parse_metadata(database):
    metadata = pd.read_excel(database.resources['resource'], skiprows=range(database.skiprow_in_metadata_file),
                             engine='openpyxl', dtype={'Patient': str, 'Group': str}).dropna(how='all', axis=0)

    metadata.insert(loc=len(metadata.columns), column='Start', value=metadata['On study date'])
    metadata.insert(loc=len(metadata.columns), column='End', value=metadata['Off study date'])
    metadata = metadata.dropna(subset='Patient')
    metadata = metadata.replace(["Yes", "No"], [True, False])
    metadata = metadata.rename(columns={'Death date': 'Event OS date'})
    dictionnary_cancer = {'LAPC': 'Pancreas', 'cNSCLC': 'Lung'}
    metadata['Cancer type'] = metadata['Cancer'].map(dictionnary_cancer)
    # metadata['Complete treatment']=
    metadata = metadata.replace('cNSCLC', 'CLLC')
    age_median = metadata['Age'].median()
    metadata['Age Group'] = np.where(metadata['Age'] > age_median, f">{age_median:.0f}", f"≤{age_median:.0f}")
    parse_medical_history(database, metadata)
    metadata.to_excel(os.path.join(database.resources['metadata']), index=False, engine='openpyxl')


def parse_medical_history(database, metadata):
    df = pd.read_excel(database.resources['medical'],
                       engine='openpyxl')
    df['ID'] = df['ID'].fillna(method='ffill')
    df['Patient'] = df['ID'].apply(lambda x: f'{int(x):03}')
    df[['Group', 'Cancer type']] = df.merge(metadata, on='Patient', how='left')[['Group', 'Cancer type']]
    df.rename(columns={'Dates ': 'Dates', 'Indication ': 'Indication'}, inplace=True)
    # Apply the function to create the 'start' and 'end' columns
    df[['start', 'end']] = pd.DataFrame(df['Dates'].apply(lambda x: split_dates(x)).tolist(), index=df.index)

    # Apply the function to create a new 'Category' column in the DataFrame
    df['Category'] = df['Systemic Therapy'].apply(find_category)
    df['Primary cancer'] = df['Indication'].apply(find_primary_tumor)
    df = df[['Patient', 'Group', 'Indication', 'Primary cancer', 'start', 'end', 'Systemic Therapy',
             'Category']]
    df.to_excel(os.path.join(database.resources['database'] + '/medical_history.xlsx'), index=False, engine='openpyxl')

    # Function to find the category for a given treatment


def find_primary_tumor(indication):
    tumor_category = {'Lung': ["lung adenocarcinoma", "lung", "lung + lingual lesions", "lung mets", ],
                      'Pancreas': ['pancreatic primary adenocarcinoma', 'pancreatic primary adenocarcinoma'],
                      'Colon': ['colon adenocarcinoma (metastatic to lung)', 'colorectal cancer',
                                'colon adenocarcinoma with lung, adrenal, and liver mets',
                                'colon adenocarcinoma with lung and adrenal mets'],
                      'Renal': [],
                      'Breast': ["metastatic breast adenocarcinoma", "metastatic breast carcinoma"],
                      'Prostate': [],
                      'Cervical': [],
                      'Ovary': ["endometrial carcinoma", "endometrial carcinoma with lung mets",
                                'endometroid adenocarcinoma with pulmonary nodules', 'endometroid adenocarcinoma'],
                      'Bladder': [],
                      'Kidney': ["renal cell carcinoma"],
                      'Other': ['sigmoid adenocarcinoma', 'follicular lymphoma', 'metastatic osteosarcoma',
                                "multiple myeloma", 'relapsed multiple myeloma',
                                "primary squamous cell carcinoma of tonsil with pulmonary nodules"]}
    for primary_tumor, tumor in tumor_category.items():
        if indication in tumor:
            return primary_tumor
    return 'Unknown'


def find_category(treatment):
    treatment_categories = {
        'Chemotherapy/Drug Therapy': [
            'adjuvant FOLFOX', 'gemcitabine/abraxane', 'mFOLFIRINOX\xa0',
            'albumin bound paclitaxel/gemcitabine', 'FOLFIRINOX\xa0',
            'FOLFOX\xa0/ FOLFOXIRI', 'capecitabine', 'cisplatin/pemetrexed',
            'pembrolizumab', 'FOLFIRI + Avastin\xa0', 'gemcitabine/abraxane\xa0',
            'cetuximab/pembro\xa0', 'Velcade and steroids and monthly bisphosphonate\xa0',
            'cytotoxan', 'pazopanib\xa0', 'letrozole', 'tamoxifen',
            'adjuvant FOLFOX plus bevacizumab\xa0', 'gemcitabine/cisplatin + avastin',
            'bevacizumab\xa0+ megace', 'gemcitabine/bevacizumab', 'paclitaxel/carboplatin',
            'paclitaxel/carboplatin/bevacizumab + avastin', 'avelumab/talazoparib',
            'Gemcitabine/Abraxane\xa0', 'afatinib\xa0',
            'avelumab', 'Palbociclib/ Letrozole\xa0', 'chemo', 'FOLFIRINOX ',
            'Chemo RT: carboplatin/paclitaxel + bilateral oropharynx and neck RT',
        ],

        'Surgery/Resection': [
            'right lower lobe segmentectomy', 'left occipital craniotomy',
            'Radical prostatectomy\xa0', 'VATS wedge resection ', 'lung lesion resection',
            'right upper lobectomy', 'left upper lobectomy', 'radical nephrectomy',
            'right mastectomy + ALND', 'pulmonary metastasectomies\xa0',
            'resection and intercalary allograft reconstruction\xa0', 'thoracotomy + chemo',
            'left lung resection +  regorafenib', 'right metastectomy',
            'mastectomy + postmastectomy RT to SVC and axillary lymph nodes, L chest wall, and sternum ',
            'resection of subaortic oligo-metastasis\xa0', 'colon adenocarcinoma resection ',
            'adrenal metastasis resection ', 'adrenalectomy', 'right upper lobectomy'
        ],

        'Radiotherapy (RT)': [
            'chemoRT', 'lung RT ', 'lung SBRT', 'lung SBRT + pembrolizumab',
            'pelvic RT', 'adrenal bed SBRT', 'lung nodule SBRT',
            'post-mastectomy RT', 'RT', 'lung SBRT '
        ],

        'Clinical Trials/Experimental Therapy': [
            '19-529 LY3214996 200MG QD + hydroxychloroquine 600MG BID',
            '18-207 ID-NIRAPARIB 300MG\xa0', '09-188: MLN9708 FOR RELAPSED/REFRACTORY MM',
            '15-042: Daratumumab/Lenalidomide/Dexamethasone\xa0',
            '19-090\xa0trial systemic tx',
            'SUPERSELECTIVE HEPATIC ANGIOGRAPHY AND RADIOEMBOLIZATION OF THE RIGHT HEPATIC ARTERY USING YTTRIUM-90 MICROSPHERES\xa0',
            'IPILIMUMAB/NIVOLUMAB\xa0', 'NIVOLUMAB/CABOZANTINIB',
            'mifamurtide then pazopanib\xa0'
        ],

        'Hormonal Therapy and Others': [
            'PERTUZUMAB/TRASTUZUMAB/DOCETAXEL\xa0', 'PERTUZUMAB/TRASTUZUMAB',
            'HP + aromatase inhibitor + LHRH agonists ',
            'hysterectomy/bilateral salpingo-oophorectomy with lymph node clearance\xa0'
        ]
    }
    for category, treatments in treatment_categories.items():
        if treatment in treatments:
            return category
    return 'Unknown'  # If the treatment is not found in any category


def split_dates(date_str):
    # Function to convert the string into two columns (start, end)
    if isinstance(date_str, str) and '-' in str(date_str):
        start_str, end_str = date_str.split('-')
        start = parse_date(start_str)
        end = parse_date(end_str)

    else:
        if isinstance(date_str, str):
            start = parse_date(date_str)
            end = start
        else:
            # If only one date is provided, use it for both start and end
            start = date_str
            end = date_str
    return start, end


def parse_date(date_str):
    # List of possible date formats
    date_formats = ['%m/%d/%Y', '%m/%d/%y', '%mm/%dd/%yy', '%Y']

    # Try each format in the list
    for fmt in date_formats:
        try:
            return datetime.strptime(date_str, fmt)
        except ValueError:
            continue  # Try the next format if this one fails

    # If none of the formats match, return an error or handle it
    raise ValueError(f"Date format of '{date_str}' is not recognized.")
