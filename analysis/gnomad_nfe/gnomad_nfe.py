import pandas as pd
import requests
import time
import os
from tqdm import tqdm

CHECKPOINT_FILE = "partial_output.csv"

def preprocess_maf(maf_file):
    maf = pd.read_csv(maf_file, low_memory=False)
    maf["Chromosome"] = maf["Chromosome"].astype(str).str.replace("chr", "", regex=False)
    maf["variant_id"] = (
        maf["Chromosome"].astype(str) + "-"
        + maf["Start_Position"].astype(str) + "-"
        + maf["Reference_Allele"].astype(str) + "-"
        + maf["Tumor_Seq_Allele2"].astype(str)
    )
    return maf

def query_gnomad(variant_id):
    query = """
    query VariantInfo($variantId: String!) {
      variant(variantId: $variantId, dataset: gnomad_r3) {
        variantId
        genome {
          ac
          an
          af
          populations {
            id
            ac
            an
          }
        }
      }
    }
    """
    url = "https://gnomad.broadinstitute.org/api"
    headers = {"Content-Type": "application/json"}
    variables = {"variantId": variant_id}

    try:
        response = requests.post(url, json={"query": query, "variables": variables}, headers=headers)
        if response.status_code != 200:
            return None
        json_response = response.json()
        if "errors" in json_response:
            return None
        return json_response.get("data", {}).get("variant", {}).get("genome", {})

    except requests.exceptions.RequestException:
        return None

def extract_population_data(populations, pop_id):
    pop = next((p for p in populations if p["id"] == pop_id), {})
    return pop.get("ac"), pop.get("an")

def enrich_variant(variant_id):
    result = {
        "variant_id": variant_id,
        "gnomAD_AC": None, "gnomAD_AN": None, "gnomAD_AF": None,
        "gnomAD_NFE_AC": None, "gnomAD_NFE_AN": None, "gnomAD_NFE_AF": None,
        "gnomAD_NFE_XX_AC": None, "gnomAD_NFE_XX_AN": None, "gnomAD_NFE_XX_AF": None,
        "gnomAD_NFE_XY_AC": None, "gnomAD_NFE_XY_AN": None, "gnomAD_NFE_XY_AF": None
    }

    genome_data = query_gnomad(variant_id)
    if not genome_data:
        return result

    result["gnomAD_AC"] = genome_data.get("ac")
    result["gnomAD_AN"] = genome_data.get("an")
    result["gnomAD_AF"] = genome_data.get("af")

    populations = genome_data.get("populations", [])
    for pop_id in ["nfe", "nfe_XX", "nfe_XY"]:
        ac, an = extract_population_data(populations, pop_id)
        af = ac / an if ac is not None and an else None
        result[f"gnomAD_{pop_id.upper()}_AC"] = ac
        result[f"gnomAD_{pop_id.upper()}_AN"] = an
        result[f"gnomAD_{pop_id.upper()}_AF"] = af

    return result

def enrich_maf_with_gnomad(maf, batch_size=10):
    processed_ids = set()
    if os.path.exists(CHECKPOINT_FILE):
        partial = pd.read_csv(CHECKPOINT_FILE)
        processed_ids.update(partial["variant_id"].tolist())
    else:
        partial = pd.DataFrame()

    to_process = maf[~maf["variant_id"].isin(processed_ids)]

    batch = []
    for idx, row in tqdm(to_process.iterrows(), total=len(to_process), desc="Processing variants"):
        variant_id = row["variant_id"]
        result = enrich_variant(variant_id)
        batch.append(result)
        time.sleep(0.5)  # Rate-limiting

        # Save batch every N variants
        if len(batch) >= batch_size:
            batch_df = pd.DataFrame(batch)
            partial = pd.concat([partial, batch_df], ignore_index=True)
            partial.to_csv(CHECKPOINT_FILE, index=False)
            batch = []

    # Save any remaining results
    if batch:
        batch_df = pd.DataFrame(batch)
        partial = pd.concat([partial, batch_df], ignore_index=True)
        partial.to_csv(CHECKPOINT_FILE, index=False)

    # Merge final results with original MAF
    final_maf = maf.merge(partial, on="variant_id", how="left")
    return final_maf

def main(maf_path, output_path):
    maf = preprocess_maf(maf_path)
    enriched_maf = enrich_maf_with_gnomad(maf)
    enriched_maf.to_csv(output_path, index=False)
    print(f"✅ Enriched MAF written to: {output_path}")

    # Optional: remove checkpoint
    if os.path.exists(CHECKPOINT_FILE):
        os.remove(CHECKPOINT_FILE)

if __name__ == "__main__":
    input_maf = "ranked_filtered_imm_viral_maf_prot_existence.csv"
    output_maf = "maf_with_gnomad_nfe.csv"
    main(input_maf, output_maf)
