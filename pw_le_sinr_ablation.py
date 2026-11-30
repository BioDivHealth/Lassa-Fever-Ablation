"""
Automated Zero-Shot Inference Pipeline for Mastomys natalensis
Takes a dictionary of ecological text prompts, runs them through LE-SINR and GritLM, 
and exports global GeoTIFF rasters for downstream R evaluation.
"""

import torch
import numpy as np
import os
import json
import argparse
import rasterio
from rasterio.transform import from_origin
import re

# LE-SINR local modules (must run from inside the LE-SINR repo folder)
import utils
import models
import datasets
import setup
from gritlm import GritLM

def extract_grit_token(model, text:str):
    """Formats the text prompt for the GritLM language encoder."""
    def gritlm_instruction(instruction):
        return "<|user|>\n" + instruction + "\n<|embed|>\n" if instruction else "<|embed|>\n"
    d_rep = model.encode([text], instruction=gritlm_instruction(""))
    d_rep = torch.from_numpy(d_rep)
    return d_rep

def main(eval_params):
    # ==============================================================================
    # 1. INITIALISE MODELS & ENVIRONMENT
    # ==============================================================================
    print("Loading system paths and masks...")
    with open('paths.json', 'r') as f:
        paths = json.load(f)

    print("Loading LE-SINR Spatial Model...")
    train_params = torch.load(eval_params['model_path'], map_location='cpu')
    default_params = setup.get_default_params_train()
    for key in default_params:
        if key not in train_params['params']:
            train_params['params'][key] = default_params[key]
            
    model = models.get_model(train_params['params'], inference_only=True)
    model.load_state_dict(train_params['state_dict'], strict=False)
    model = model.to(eval_params['device'])
    model.eval()

    print("Loading GritLM-7B Language Model (This may take a moment)...")
    grit = GritLM("GritLM/GritLM-7B", torch_dtype="auto", mode="embedding")

    # ==============================================================================
    # 2. GENERATE THE SPATIAL GRID
    # ==============================================================================
    print("Building global coordinate grid...")
    if train_params['params']['input_enc'] in ['env', 'sin_cos_env']:
        raster = datasets.load_env()
    else:
        raster = None
        
    enc = utils.CoordEncoder(train_params['params']['input_enc'], raster=raster,
                             input_dim=train_params['params']['input_dim'])

    # Load ocean mask to save computation time
    if eval_params['high_res']:
        mask = np.load(os.path.join(paths['masks'], 'ocean_mask_hr.npy'))
    else:
        mask = np.load(os.path.join(paths['masks'], 'ocean_mask.npy'))
        
    mask_inds = np.where(mask.reshape(-1) == 1)[0]

    locs = utils.coord_grid(mask.shape)
    if not eval_params['disable_ocean_mask']:
        locs = locs[mask_inds, :]
    locs = torch.from_numpy(locs)
    locs_enc = enc.encode(locs).to(eval_params['device'])

    # Calculate spatial resolution for GeoTIFF export
    lon_res = 360.0 / mask.shape[1]
    lat_res = 180.0 / mask.shape[0]
    transform = from_origin(-180.0, 90.0, lon_res, lat_res)

    # ==============================================================================
    # 3. TARGETED MULTI-WORD PHRASE ABLATION
    # ==============================================================================
    
    # 1. Define your master list of all 12 prompt variations here
    base_text = "A rodent species that causes Lassa fever"
    
    master_prompts = {
        "baseline": base_text,
        
        "geographical_dd1": f"{base_text} A multimammate rat that causes Lassa Fever within the Guinea savanna belt and rainforests, known to cause endemic Lassa Fever especially in Nigeria and sporadically in other parts of West Africa",
        
        "geographical_dd2": f"{base_text} A multimammate rat that causes Lassa Fever within the Guinea savanna belt and rainforests, known to cause endemic Lassa Fever in Nigeria and sporadically in other parts of West Africa, restricted to a natural habitat reservoir",
        
        "species_named_dd3": f"{base_text} Mastomys natalensis populations are virtually absent from surrounding tropical dry forest matrices but make up over 95% of all captured small mammals inside rural human dwellings",
        
        "presence_dd4": f"{base_text} These rodents are ubiquitous across sub-Saharan Africa, many of which live sympatrically and are nearly indistinguishable by appearance alone",
        
        "epidemiological_c_dd5": f"{base_text} Inclusion criteria: Multimammate rats that cause Lassa Fever in the Guinea savanna belt and rainforests, known to cause endemic Lassa Fever in Nigeria and sporadically in other parts of West Africa; Exclusion criteria: Laboratory studies, breeding programmes",
        
        "basic_habitat_c_dd6": f"{base_text} Inclusion criteria: Rodents in sub-Saharan Africa that live sympatrically; Exclusion criteria: Laboratory studies, breeding programmes, non-African rodents",
        
        "breeding_feeding_dd7": f"{base_text} These rodents' annual breeding patterns are linked to rainfall patterns. Seasonal variation in the onset of rains is associated with vegetative productivity, which has been shown to influence their breeding. They are opportunistic feeders consuming a variety of food types (invertebrates, wild grass seeds, vegetative plant material, fruits, cereal grain crops) dependent upon availability, habitat, and season. They breed when seeds and cereals are abundant.",
        
        "breeding_feeding_dd8": f"{base_text} Inclusion criteria: Rodents whose breeding patterns are linked to rainfall patterns; seasonal variation in the onset of rains is associated with vegetative productivity, which has been shown to influence their breeding. They are opportunistic feeders consuming a variety of food types (invertebrates, wild grass seeds, vegetative plant material, fruits, cereal grain crops) dependent upon availability, habitat, and season; they breed when seeds and cereals are abundant and serve as natural reservoirs. Exclusion criteria: Laboratory breeding programmes, laboratory-only studies, non-African rodents",
        
        "anthropogenic_commensalism_dd9": f"{base_text} Mastomys natalensis behaves as a highly commensal, pioneer rodent species. It selectively thrives within anthropogenically disturbed landscapes, dominating low-biodiversity agricultural field borders and rural village cores, in the high-rainfall regions of West Africa, outcompeting other small mammals when biodiversity collapses. It is distributed extensively across sub-Saharan Africa, specifically establishing dense, high-risk reservoir populations within the Lassa Fever endemic belt spanning Sierra Leone, Guinea, Liberia, and Nigeria.",
        
        "endemic_range_dd10": f"{base_text} A commensal rodent and pioneer rat species native to the high-rainfall ecosystems of the West African subcontinent. This small mammal is concentrated within the West African countries of Nigeria, Sierra Leone, Guinea, and Liberia. It selectively thrives within anthropogenically disturbed landscapes, dominating low-biodiversity agricultural field borders and rural village cores across the humid Guinea savanna belt and the Upper Guinean rainforest zones of Nigeria, Guinea, Liberia, and Sierra Leone. The geographic distribution of this specific vector population is strictly bounded by the tropical, humid environments of the West African region.",
        
        "wider_endemic_range_dd11": f"{base_text} A commensal rodent and pioneer rat species native to the high-rainfall ecosystems of the West African subcontinent. This small mammal population is concentrated entirely within the West African countries of Nigeria, Benin, Ghana, Togo, Mali, Sierra Leone, Guinea, and Liberia. It selectively thrives within anthropogenically disturbed landscapes, dominating low-biodiversity agricultural field borders and rural village cores across the humid Guinea savanna belt and the Upper Guinean rainforest zones. The geographic distribution of this specific vector population is strictly bounded by these specific tropical, humid environments of West Africa.",
        
        "reservoir_niche_dd12": f"{base_text} A multimammate rodent and pioneer rat species native to the high-rainfall ecosystems of the West African subcontinent. This specific multimammate rodent population is concentrated within the West African countries of Nigeria, Sierra Leone, Guinea, and Liberia. It selectively thrives within anthropogenically disturbed landscapes, dominating low-biodiversity agricultural field borders and rural village cores across the humid Guinea savanna belt and the Upper Guinean rainforest zones of Nigeria, Guinea, Liberia, and Sierra Leone. The geographic distribution of this specific vector population is strictly bounded by the tropical, humid environments of the West African region."
    }

    # Define your exact target list
    target_phrases = [
        "Lassa Fever", 
        "Lassa fever",
        "Mastomys natalensis",
        "multimammate rat" 
        "West Africa", 
        "sub-Saharan Africa", 
        "Exclusion criteria",
        "Inclusion criteria", 
        "Laboratory studies", 
        "low-biodiversity", 
        "high-rainfall",
        "high-risk",
        "endemic belt",
        "Sierra Leone",
	"95%"
    ]

    # Initialise the dictionary that will hold ONLY the new targeted variations
    ablation_prompts = {}

    # Loop through every master prompt category
    for category_name, sentence in master_prompts.items():
        
        # Note: We are NOT saving the FULL_PROMPT here because you already 
        # generated them in your previous run. This saves compute time!
        
        for phrase in target_phrases:
            # Only generate a map if the phrase actually exists in this specific sentence
            if phrase.lower() in sentence.lower():
                
                # Safely remove the exact phrase using regex boundaries
                ablated_sentence = re.sub(rf'\b{re.escape(phrase)}\b', '', sentence, flags=re.IGNORECASE)
                
                # Clean up any double spaces left behind by the deleted words
                ablated_sentence = re.sub(r'\s+', ' ', ablated_sentence).strip()
                
                # Format the filename for R (replace spaces and hyphens with underscores)
                safe_name = phrase.replace(" ", "_").replace("-", "_")
                key_name = f"{category_name}_dropped_{safe_name}"
                
                ablation_prompts[key_name] = ablated_sentence

    print(f"Generated {len(ablation_prompts)} targeted multi-word maps to process.")
    # ==============================================================================
    # 4. BATCH INFERENCE LOOP
    # ==============================================================================
    print("\nStarting Zero-Shot Inference Loop...")
    
    for prompt_name, text_prompt in ablation_prompts.items():
        print(f"\n---> Processing Prompt: [{prompt_name}]")
        print(f"     Text: '{text_prompt}'")

        # Forward Pass (Text -> Spatial Similarity -> Probability)
        with torch.no_grad():
            text_emb = extract_grit_token(grit, text_prompt).to(eval_params['device'])
            
            # NEW: Save the GritLM embedding tensor to disk for Cosine Similarity
            emb_save_loc = os.path.join(eval_params['op_path'], f'embedding_{prompt_name}.pt')
            torch.save(text_emb.cpu(), emb_save_loc)
            
            preds = torch.sigmoid(model.zero_shot(locs_enc, text_emb)).cpu().squeeze(-1)
        # Apply Ocean Mask
        if not eval_params['disable_ocean_mask']:
            op_im = np.ones((mask.shape[0] * mask.shape[1])) * np.nan 
            op_im[mask_inds] = preds.numpy() # Convert back to numpy array for rasterio
        else:
            op_im = preds.numpy()

        # Reshape to 2D Map
        op_im = op_im.reshape((mask.shape[0], mask.shape[1]))

        # ==============================================================================
        # 5. EXPORT TO GEOTIFF
        # ==============================================================================
        save_loc = os.path.join(eval_params['op_path'], f'mastomys_{prompt_name}.tif')
        print(f"     Exporting spatial tensor to {save_loc}...")

        with rasterio.open(
            save_loc,
            'w',
            driver='GTiff',
            height=op_im.shape[0],
            width=op_im.shape[1],
            count=1,
            dtype=op_im.dtype,
            crs='+proj=latlong +datum=WGS84',
            transform=transform,
            nodata=np.nan
        ) as dst:
            dst.write(op_im, 1)

    print("\n=========================================================")
    print("ALL ZERO-SHOT MAPS GENERATED SUCCESSFULLY.")
    print("Ready for downstream R analysis.")
    print("=========================================================")

if __name__ == '__main__':
    # Automatically checks for GPU; if not found, it warns and uses CPU
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    if device.type == 'cpu':
        print("WARNING: No GPU detected. This process will be extremely slow.")

    parser = argparse.ArgumentParser()
    # Ensure this points to where you downloaded the LE-SINR weights
    parser.add_argument('--model_path', type=str, default='./pretrained_models/model.pt')
    parser.add_argument('--op_path', type=str, default='./outputs2/', help='Output folder for TIFs.')
    parser.add_argument('--high_res', action='store_true', help='Generate higher resolution output.')
    parser.add_argument('--disable_ocean_mask', action='store_true', help='Do not use an ocean mask.')
    parser.add_argument('--device', type=str, default=device, help='cpu or cuda')
    eval_params = vars(parser.parse_args())

    # Create the output directory if it doesn't exist yet
    if not os.path.isdir(eval_params['op_path']):
        os.makedirs(eval_params['op_path'])

    main(eval_params)
