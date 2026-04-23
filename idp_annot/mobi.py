import requests
import pandas as pd
from tqdm import tqdm
import time
import logging

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s [%(levelname)s] %(message)s')

# Retry parameters
MAX_RETRIES = 3
RETRY_DELAY = 2

def query_prediction_disorder_priority_fraction(uniprot_id):
    url = f'https://mobidb.org/api/download_page?limit=1&acc={uniprot_id}&ncbi_taxon_id=9606'
    retries = 0

    while retries < MAX_RETRIES:
        try:
            response = requests.get(url, timeout=10)  # 10 second timeout per request
            response.raise_for_status()
            data = response.json()

            records = data.get('data', [])
            if not records:
                logging.warning(f"No records found for UniProt ID: {uniprot_id}")
                return {"uniprot_id": uniprot_id, "disorder_priority_fraction": None}

            record = records[0]
            prediction_disorder = record.get("prediction-disorder-priority", {})
            content_fraction = prediction_disorder.get("content_fraction", None)

            return {
                "uniprot_id": uniprot_id,
                "disorder_priority_fraction": content_fraction
            }

        except requests.exceptions.Timeout:
            logging.warning(f"Timeout for {uniprot_id}, retrying...")
        except requests.exceptions.RequestException as e:
            logging.error(f"Request error for {uniprot_id}: {e}")
            break 
        except ValueError as e:
            logging.error(f"JSON decode error for {uniprot_id}: {e}")
            break

        retries += 1
        time.sleep(RETRY_DELAY)

    return {"uniprot_id": uniprot_id, "disorder_priority_fraction": None}


# Load MAF
try:
    MAF = pd.read_csv('ranked_filtered_maf_popmax_nfe.csv', sep=',', low_memory=False)
except FileNotFoundError:
    logging.critical("Input MAF file not found.")
    raise

if 'uniprotswissprot' not in MAF.columns:
    raise KeyError("The column 'uniprotswissprot' is missing from the input file.")

# Query API
unique_ids = MAF['uniprotswissprot'].dropna().unique()
logging.info(f"Querying MobiDB for {len(unique_ids)} unique UniProt IDs...")

annotations_list = []
for uid in tqdm(unique_ids, desc="Fetching MobiDB data"):
    annotations_list.append(query_prediction_disorder_priority_fraction(uid))

# Merge results
annotations_df = pd.DataFrame(annotations_list)
MAF_annotated = MAF.merge(annotations_df, left_on='uniprotswissprot', right_on='uniprot_id', how='left')
MAF_annotated.drop(columns='uniprot_id', inplace=True)

# Save result
output_file = 'ranked_filtered_maf_popmax_nfe_idp.csv'
MAF_annotated.to_csv(output_file, index=False)
logging.info(f"Annotated MAF saved to '{output_file}'")
