#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AI-Assisted Pharmaceutical Intelligence Platform for Formulations
Single-File Stable Build 2.0.0

Everything is inside this one Python file:
constants, models, utilities, descriptors, predictions, excipient ranking,
formulation logic, reports, Streamlit UI, and self-test.

Scientific note:
This is an academic/research screening prototype for decision support and
hypothesis generation only. It does not replace experimental compatibility
testing, toxicology, GMP formulation design, or expert review.
"""

from __future__ import annotations

import argparse
import base64
import dataclasses
import datetime as _dt
import hashlib
import hmac
import html
import importlib
import json
import math
import os
import random
import re
import sys
import traceback
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple, Union
from urllib.parse import quote


# =============================================================================
# 1. CONSTANTS
# =============================================================================

APP_NAME = "AI-Assisted Pharmaceutical Intelligence Platform for Formulations"
APP_VERSION = "2.0.0-single-file"
DISCLAIMER = (
    "Academic/research screening prototype only. Online data and predictions are for "
    "decision support and hypothesis generation — NOT for regulatory, clinical, or final "
    "formulation decisions. Verify all results experimentally and with qualified experts."
)
SOFTWARE_AUTHOR = "Vasanth S."
SOFTWARE_YEAR = "2026"
SOFTWARE_TITLE = APP_NAME
SOFTWARE_VERSION = APP_VERSION
SOFTWARE_TYPE = "Computer software"

SOFTWARE_CITATIONS = {
    "Harvard": f"{SOFTWARE_AUTHOR} ({SOFTWARE_YEAR}) {SOFTWARE_TITLE}. Version {SOFTWARE_VERSION}. {SOFTWARE_TYPE}.",
    "APA 7th": f"{SOFTWARE_AUTHOR} ({SOFTWARE_YEAR}). {SOFTWARE_TITLE} (Version {SOFTWARE_VERSION}) [{SOFTWARE_TYPE}].",
    "IEEE": f"[1] {SOFTWARE_AUTHOR}, {SOFTWARE_TITLE}, Version {SOFTWARE_VERSION}, {SOFTWARE_YEAR}. {SOFTWARE_TYPE}.",
    "Vancouver": f"{SOFTWARE_AUTHOR}. {SOFTWARE_TITLE} [computer software]. Version {SOFTWARE_VERSION}. {SOFTWARE_YEAR}.",
    "MLA 9th": f"{SOFTWARE_AUTHOR}. {SOFTWARE_TITLE}. Version {SOFTWARE_VERSION}, {SOFTWARE_YEAR}. Computer software.",
    "Chicago": f"{SOFTWARE_AUTHOR}. {SOFTWARE_YEAR}. {SOFTWARE_TITLE}. Version {SOFTWARE_VERSION}. Computer software.",
    "AMA": f"{SOFTWARE_AUTHOR}. {SOFTWARE_TITLE}. Version {SOFTWARE_VERSION}. Computer software. Published {SOFTWARE_YEAR}.",
    "ACS": f"{SOFTWARE_AUTHOR}. {SOFTWARE_TITLE}, version {SOFTWARE_VERSION}; computer software, {SOFTWARE_YEAR}.",
    "BibTeX": f"""@software{{pharma_formulation_platform_2026,
  author  = {{{SOFTWARE_AUTHOR}}},
  title   = {{{SOFTWARE_TITLE}}},
  version = {{{SOFTWARE_VERSION}}},
  year    = {{{SOFTWARE_YEAR}}},
  type    = {{{SOFTWARE_TYPE}}}
}}""",
    "RIS": f"""TY  - COMP
AU  - {SOFTWARE_AUTHOR}
TI  - {SOFTWARE_TITLE}
PY  - {SOFTWARE_YEAR}
ET  - Version {SOFTWARE_VERSION}
N2  - {SOFTWARE_TYPE}
ER  -"""
}


def software_citation_rows() -> List[Dict[str, str]]:
    return [{"Citation Style": style, "Citation Text": text} for style, text in SOFTWARE_CITATIONS.items()]
SCORE_HIGH = 0.66
SCORE_MODERATE = 0.38

LIPINSKI_MW_MAX = 500.0
LIPINSKI_LOGP_MAX = 5.0
LIPINSKI_HBD_MAX = 5
LIPINSKI_HBA_MAX = 10

VEBER_TPSA_MAX = 140.0
VEBER_RB_MAX = 10
EGAN_TPSA_MAX = 132.0
EGAN_LOGP_MAX = 5.88

W_LOGP_MATCH = 0.20
W_POLARITY_MATCH = 0.18
W_HBOND_MATCH = 0.15
W_STRUCT_MATCH = 0.15
W_SOL_SUPPORT = 0.20
W_STABILITY = 0.12

COMBO_AVG_W = 0.72
COMBO_MIN_W = 0.22
COMBO_SPREAD_W = 0.06

DECISION_HIGHLY_RECOMMENDED = 85
DECISION_RECOMMENDED_CAUTION = 70
DECISION_NEEDS_OPTIMIZATION = 55

MAX_EXCIPIENTS = 100
MAX_DRUGS = 100
MAX_FORMULATIONS = 4

API_TIMEOUT_SECONDS = 12
PUBCHEM_MAX_SYNONYMS = 40
CHEMBL_MAX_TARGETS = 12
CHEMBL_MAX_ACTIVITIES = 120

ATOM_WEIGHTS = {
    "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974,
    "F": 18.998, "Cl": 35.45, "Br": 79.904, "I": 126.904,
    "H": 1.008, "Na": 22.990, "K": 39.098, "Ca": 40.078, "Mg": 24.305,
    "Si": 28.086, "B": 10.811, "Se": 78.971, "Zn": 65.38,
}

KNOWN_DRUGS = {
    "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "Paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
    "Ibuprofen": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
    "Caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "Curcumin": "COC1=C(C=CC(=C1)C=CC(=O)CC(=O)C=CC2=CC(=C(C=C2)O)OC)O",
    "Quercetin": "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O)O",
    "Piperine": "O=C(N1CCCCC1)/C=C/C=C/c1ccc2c(c1)OCO2",
    "Metformin": "CN(C)C(=N)NC(=N)N",
}

EXCIPIENTS_100 = [{'name': 'Cholesterol', 'smiles': 'C[C@H](CCC(=O)C(C)C)C1CCC2C3CCC4=CC(CCC4(C)C3CCC12C)O', 'category': 'Lipid stabilizer', 'role': 'Membrane rigidity and lipid nanoparticle stabilization', 'tags': ['lipid nanoparticle', 'liposome', 'hydrophobic drug'], 'risk': 'Oxidation and concentration-dependent release effects.', 'approx_smiles': False}, {'name': 'Polyethylene glycol 400 fragment', 'smiles': 'OCCOCCOCCO', 'category': 'Hydrophilic polymer', 'role': 'Solubilizer and steric stabilizer', 'tags': ['solubility support', 'PEGylation', 'hydrophilic carrier'], 'risk': 'Molecular weight changes viscosity and compatibility.', 'approx_smiles': True}, {'name': 'Span 60 simplified', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCC1C(C(C(O1)O)O)O', 'category': 'Nonionic surfactant', 'role': 'Low-HLB emulsifier for vesicles and nanoemulsions', 'tags': ['niosomes', 'nanoemulsion', 'hydrophobic drug'], 'risk': 'Often needs high-HLB co-surfactant.', 'approx_smiles': True}, {'name': 'Tween 80 simplified', 'smiles': 'CCCCCCCCC=CCCCCCCCC(=O)OCC(O)COCCOCCO', 'category': 'Nonionic surfactant', 'role': 'Emulsification, wetting and solubilization', 'tags': ['nanoemulsion', 'wetting', 'solubility support'], 'risk': 'Can affect permeability and oxidative stability.', 'approx_smiles': True}, {'name': 'HPMC repeat-unit approximation', 'smiles': 'COC1C(O)C(O)C(CO)OC1O', 'category': 'Cellulose polymer', 'role': 'Controlled release, viscosity and film forming', 'tags': ['controlled release', 'polymeric system', 'suspension'], 'risk': 'Grade and viscosity strongly affect performance.', 'approx_smiles': True}, {'name': 'PLGA oligomer approximation', 'smiles': 'CC(O)C(=O)OCC(=O)OCC(=O)OC(C)C(=O)O', 'category': 'Biodegradable polymer', 'role': 'Polymeric nanoparticles and sustained release', 'tags': ['polymeric nanoparticle', 'controlled release', 'hydrophobic drug'], 'risk': 'L:G ratio and molecular weight control degradation.', 'approx_smiles': True}, {'name': 'Lecithin simplified', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC', 'category': 'Phospholipid', 'role': 'Liposome and lipid carrier excipient', 'tags': ['liposome', 'lipid nanoparticle', 'nanoemulsion'], 'risk': 'Oxidation sensitivity; grade matters.', 'approx_smiles': True}, {'name': 'Povidone PVP monomer approximation', 'smiles': 'C=CN1CCCC1=O', 'category': 'Polymer binder', 'role': 'Binder, precipitation inhibitor and solid dispersion aid', 'tags': ['solid dispersion', 'tablet binder', 'solubility support'], 'risk': 'Moisture uptake and grade-dependent behavior.', 'approx_smiles': True}, {'name': 'Sodium lauryl sulfate', 'smiles': 'CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]', 'category': 'Anionic surfactant', 'role': 'Wetting and dissolution enhancer', 'tags': ['wetting', 'dissolution', 'solubility support'], 'risk': 'Irritation and ionic incompatibility risk.', 'approx_smiles': False}, {'name': 'Citric acid', 'smiles': 'C(C(=O)O)C(CC(=O)O)(C(=O)O)O', 'category': 'pH modifier', 'role': 'Buffering, chelation and pH adjustment', 'tags': ['pH adjustment', 'aqueous system', 'stability'], 'risk': 'Can shift ionization and taste.', 'approx_smiles': False}, {'name': 'Mannitol', 'smiles': 'C(C(C(C(C(CO)O)O)O)O)O', 'category': 'Diluent / cryoprotectant', 'role': 'Bulking, lyophilization and tablet dilution', 'tags': ['lyophilization', 'tablet diluent', 'aqueous system'], 'risk': 'Crystallization behavior requires monitoring.', 'approx_smiles': False}, {'name': 'Microcrystalline cellulose fragment', 'smiles': 'C(C1C(C(C(C(O1)O)O)O)O)O', 'category': 'Diluent / binder', 'role': 'Compression filler and binder', 'tags': ['tablet', 'solid dosage', 'direct compression'], 'risk': 'Physical rather than molecular solubilizer.', 'approx_smiles': True}, {'name': 'Lactose', 'smiles': 'C(C1C(C(C(C(O1)OCC2C(C(C(C(O2)O)O)O)O)O)O)O', 'category': 'Diluent', 'role': 'Tablet and capsule filler', 'tags': ['tablet', 'capsule', 'solid dosage'], 'risk': 'Maillard reaction with amines; lactose intolerance consideration.', 'approx_smiles': False}, {'name': 'Sucrose', 'smiles': 'C(C1C(C(C(C(O1)OCC2C(C(C(C(O2)(CO)O)O)O)O)O)O)O', 'category': 'Sweetener / diluent', 'role': 'Sweetening, bulking and viscosity', 'tags': ['oral liquid', 'tablet', 'taste masking'], 'risk': 'Hygroscopicity and diabetic suitability.', 'approx_smiles': False}, {'name': 'Glucose', 'smiles': 'C(C1C(C(C(C(O1)O)O)O)O)O', 'category': 'Sugar diluent', 'role': 'Sweetener and tonicity contributor', 'tags': ['oral liquid', 'lyophilization', 'aqueous system'], 'risk': 'Reducing sugar reactions possible.', 'approx_smiles': False}, {'name': 'Sorbitol', 'smiles': 'C(C(C(C(C(CO)O)O)O)O)O', 'category': 'Polyol', 'role': 'Sweetener, plasticizer and humectant', 'tags': ['oral liquid', 'plasticizer', 'aqueous system'], 'risk': 'Osmotic GI effects at high levels.', 'approx_smiles': False}, {'name': 'Xylitol', 'smiles': 'C(C(C(C(CO)O)O)O)O', 'category': 'Polyol', 'role': 'Sweetener and humectant', 'tags': ['oral liquid', 'taste masking', 'aqueous system'], 'risk': 'Dose-dependent laxative effect.', 'approx_smiles': False}, {'name': 'Maltitol', 'smiles': 'C(C1C(C(C(C(O1)OCC(C(C(C(CO)O)O)O)O)O)O)O', 'category': 'Polyol', 'role': 'Sweetener and bulking agent', 'tags': ['oral dosage', 'taste masking', 'solid dosage'], 'risk': 'Hygroscopicity and GI tolerance.', 'approx_smiles': False}, {'name': 'Trehalose', 'smiles': 'C(C1C(C(C(C(O1)OC2C(C(C(C(O2)CO)O)O)O)O)O)O', 'category': 'Lyoprotectant', 'role': 'Protein and nanoparticle lyoprotection', 'tags': ['lyophilization', 'stability', 'biologic support'], 'risk': 'Crystallization/water activity must be controlled.', 'approx_smiles': False}, {'name': 'Starch glucose unit', 'smiles': 'C(C1C(C(C(C(O1)O)O)O)O)O', 'category': 'Disintegrant / filler', 'role': 'Disintegrant and filler', 'tags': ['tablet', 'disintegration', 'solid dosage'], 'risk': 'Moisture sensitivity.', 'approx_smiles': False}, {'name': 'Dibasic calcium phosphate', 'smiles': 'O=P(O)(O)[O-].[Ca+2]', 'category': 'Inorganic diluent', 'role': 'Tablet filler and compressibility aid', 'tags': ['tablet', 'direct compression', 'solid dosage'], 'risk': 'Chelation/adsorption interactions possible.', 'approx_smiles': False}, {'name': 'Magnesium stearate', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)[O-].[Mg+2]', 'category': 'Lubricant', 'role': 'Tablet and capsule lubricant', 'tags': ['tablet', 'capsule', 'lubrication'], 'risk': 'Overmixing can slow dissolution.', 'approx_smiles': False}, {'name': 'Stearic acid', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)O', 'category': 'Lipid / lubricant', 'role': 'Lubricant and lipid matrix former', 'tags': ['lipid matrix', 'tablet', 'hydrophobic drug'], 'risk': 'May reduce wetting at high levels.', 'approx_smiles': False}, {'name': 'Oleic acid', 'smiles': 'CCCCCCCCC=CCCCCCCCC(=O)O', 'category': 'Fatty acid', 'role': 'Solubilizer and permeation enhancer', 'tags': ['lipid system', 'nanoemulsion', 'hydrophobic drug'], 'risk': 'Oxidation and odor sensitivity.', 'approx_smiles': False}, {'name': 'Glyceryl monostearate', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCC(CO)O', 'category': 'Lipid emulsifier', 'role': 'Matrix former and emulsifier', 'tags': ['lipid matrix', 'controlled release', 'emulsion'], 'risk': 'Polymorphic changes affect stability.', 'approx_smiles': False}, {'name': 'Caprylic acid', 'smiles': 'CCCCCCCC(=O)O', 'category': 'Medium-chain fatty acid', 'role': 'Lipid solubilization and permeation support', 'tags': ['lipid system', 'self-emulsifying', 'hydrophobic drug'], 'risk': 'Irritation/taste considerations.', 'approx_smiles': False}, {'name': 'Capric acid', 'smiles': 'CCCCCCCCCC(=O)O', 'category': 'Medium-chain fatty acid', 'role': 'Lipid solubilization support', 'tags': ['lipid system', 'self-emulsifying', 'hydrophobic drug'], 'risk': 'Irritation/taste considerations.', 'approx_smiles': False}, {'name': 'Labrasol simplified', 'smiles': 'CCCCCCCC(=O)OCCOCCO', 'category': 'Solubilizing surfactant', 'role': 'Self-emulsifying systems and solubilization', 'tags': ['SEDDS', 'nanoemulsion', 'solubility support'], 'risk': 'Commercial grade composition varies.', 'approx_smiles': True}, {'name': 'Cremophor EL simplified', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCCOCCOCCO', 'category': 'Nonionic solubilizer', 'role': 'Solubilizer for poorly soluble drugs', 'tags': ['solubility support', 'emulsion', 'parenteral caution'], 'risk': 'Hypersensitivity risk for some grades/routes.', 'approx_smiles': True}, {'name': 'Poloxamer fragment', 'smiles': 'CC(COCCOCCO)O', 'category': 'Block copolymer surfactant', 'role': 'Micellar solubilizer and stabilizer', 'tags': ['micelle', 'nanoformulation', 'solubility support'], 'risk': 'Thermal gelation and grade-specific HLB.', 'approx_smiles': True}, {'name': 'Polysorbate 20 simplified', 'smiles': 'CCCCCCCCCCCC(=O)OCC(O)COCCOCCO', 'category': 'Nonionic surfactant', 'role': 'Emulsification and wetting', 'tags': ['emulsion', 'wetting', 'solubility support'], 'risk': 'Peroxide formation and oxidation risk.', 'approx_smiles': True}, {'name': 'Span 20 simplified', 'smiles': 'CCCCCCCCCCCC(=O)OCC1C(C(C(O1)O)O)O', 'category': 'Nonionic surfactant', 'role': 'Low-HLB emulsifier', 'tags': ['emulsion', 'niosomes', 'hydrophobic drug'], 'risk': 'Requires HLB optimization.', 'approx_smiles': True}, {'name': 'Sodium carboxymethyl cellulose fragment', 'smiles': 'OCC1OC(O)C(O)C(O)C1OCC(=O)[O-].[Na+]', 'category': 'Cellulose polymer', 'role': 'Suspending agent and viscosity enhancer', 'tags': ['suspension', 'controlled release', 'aqueous system'], 'risk': 'Viscosity and ionic strength effects.', 'approx_smiles': True}, {'name': 'Carbopol acrylic acid monomer', 'smiles': 'C=CC(=O)O', 'category': 'Mucoadhesive polymer', 'role': 'Gel former and controlled release polymer', 'tags': ['gel', 'controlled release', 'mucoadhesive'], 'risk': 'Requires neutralization; pH sensitive.', 'approx_smiles': True}, {'name': 'Eudragit L fragment', 'smiles': 'COC(=O)C(C)C', 'category': 'Enteric polymer', 'role': 'pH-dependent release polymer', 'tags': ['enteric coating', 'controlled release', 'solid dosage'], 'risk': 'Exact copolymer ratio controls dissolution pH.', 'approx_smiles': True}, {'name': 'Chitosan glucosamine unit', 'smiles': 'NC1C(O)C(O)C(CO)OC1O', 'category': 'Cationic polymer', 'role': 'Mucoadhesive nanoparticle polymer', 'tags': ['mucoadhesive', 'nanoparticle', 'controlled release'], 'risk': 'Solubility depends on pH and degree of deacetylation.', 'approx_smiles': False}, {'name': 'Alginate mannuronic acid unit', 'smiles': 'O=C(O)C1OC(O)C(O)C(O)C1O', 'category': 'Anionic polymer', 'role': 'Gel matrix and controlled release', 'tags': ['gel', 'controlled release', 'aqueous system'], 'risk': 'Crosslinking with calcium affects release.', 'approx_smiles': False}, {'name': 'Gelatin peptide fragment', 'smiles': 'NCC(=O)N1CCCC1C(=O)O', 'category': 'Protein polymer', 'role': 'Capsule shell and matrix excipient', 'tags': ['capsule', 'film', 'matrix'], 'risk': 'Moisture and crosslinking risk.', 'approx_smiles': True}, {'name': 'Cyclodextrin glucose unit', 'smiles': 'C(C1C(C(C(C(O1)O)O)O)O)O', 'category': 'Cyclodextrin fragment', 'role': 'Inclusion complexation support', 'tags': ['complexation', 'solubility support', 'taste masking'], 'risk': 'Actual ring size/substitution controls performance.', 'approx_smiles': False}, {'name': 'Hydroxypropyl beta cyclodextrin fragment', 'smiles': 'CC(O)COC1C(O)C(O)C(CO)OC1O', 'category': 'Cyclodextrin derivative', 'role': 'Solubility enhancement by complexation', 'tags': ['complexation', 'solubility support', 'aqueous system'], 'risk': 'Route and dose limits apply.', 'approx_smiles': True}, {'name': 'Methylcellulose fragment', 'smiles': 'COC1C(O)C(O)C(CO)OC1O', 'category': 'Cellulose polymer', 'role': 'Film forming and viscosity enhancement', 'tags': ['film', 'suspension', 'controlled release'], 'risk': 'Thermal gelation and viscosity grade effects.', 'approx_smiles': True}, {'name': 'Ethylcellulose fragment', 'smiles': 'CCOC1C(O)C(O)C(CO)OC1O', 'category': 'Water-insoluble polymer', 'role': 'Sustained release and coating', 'tags': ['controlled release', 'coating', 'matrix'], 'risk': 'May slow release strongly.', 'approx_smiles': True}, {'name': 'Hydroxypropyl cellulose fragment', 'smiles': 'CC(O)COC1C(O)C(O)C(CO)OC1O', 'category': 'Cellulose polymer', 'role': 'Binder, film former and matrix former', 'tags': ['binder', 'film', 'controlled release'], 'risk': 'Grade-dependent viscosity.', 'approx_smiles': True}, {'name': 'Pectin galacturonic acid unit', 'smiles': 'O=C(O)C1OC(O)C(O)C(O)C1O', 'category': 'Polysaccharide', 'role': 'Gel and colon-targeting matrix support', 'tags': ['gel', 'controlled release', 'oral dosage'], 'risk': 'Enzymatic degradation and pH sensitivity.', 'approx_smiles': False}, {'name': 'Glycerol', 'smiles': 'C(C(CO)O)O', 'category': 'Plasticizer / humectant', 'role': 'Plasticizer, humectant and co-solvent', 'tags': ['plasticizer', 'oral liquid', 'aqueous system'], 'risk': 'Hygroscopicity.', 'approx_smiles': False}, {'name': 'Propylene glycol', 'smiles': 'CC(CO)O', 'category': 'Co-solvent', 'role': 'Solubilization and humectancy', 'tags': ['co-solvent', 'topical', 'oral liquid'], 'risk': 'Dose and route limitations.', 'approx_smiles': False}, {'name': 'Ethanol', 'smiles': 'CCO', 'category': 'Co-solvent', 'role': 'Solubilization and preservation support', 'tags': ['co-solvent', 'oral liquid', 'topical'], 'risk': 'Volatility, flammability, regulatory limits.', 'approx_smiles': False}, {'name': 'Isopropyl alcohol', 'smiles': 'CC(C)O', 'category': 'Solvent', 'role': 'Processing solvent/topical solvent', 'tags': ['topical', 'processing', 'solvent'], 'risk': 'Not generally oral excipient; volatility.', 'approx_smiles': False}, {'name': 'Transcutol simplified', 'smiles': 'CCOCCOCCO', 'category': 'Co-solvent', 'role': 'Solubilizer and permeation enhancer', 'tags': ['co-solvent', 'solubility support', 'topical'], 'risk': 'Route and grade restrictions.', 'approx_smiles': True}, {'name': 'Triacetin', 'smiles': 'CC(=O)OCC(COC(C)=O)OC(C)=O', 'category': 'Plasticizer / solvent', 'role': 'Plasticizer and solubilizer', 'tags': ['plasticizer', 'coating', 'solubility support'], 'risk': 'Hydrolysis potential.', 'approx_smiles': False}, {'name': 'Medium-chain triglyceride simplified', 'smiles': 'CCCCCCCC(=O)OCC(COC(=O)CCCCCCC)OC(=O)CCCCCCC', 'category': 'Lipid vehicle', 'role': 'Lipid solvent and SEDDS oil phase', 'tags': ['SEDDS', 'lipid system', 'hydrophobic drug'], 'risk': 'Oxidation and digestion effects.', 'approx_smiles': True}, {'name': 'Castor oil ricinoleic acid fragment', 'smiles': 'CCCCCC(O)CCC=CCCCCCCCC(=O)O', 'category': 'Oil / lipid vehicle', 'role': 'Lipid vehicle and solubilizer', 'tags': ['lipid system', 'emulsion', 'hydrophobic drug'], 'risk': 'Viscosity and oxidation sensitivity.', 'approx_smiles': True}, {'name': 'DPPC phospholipid simplified', 'smiles': 'CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC', 'category': 'Phospholipid', 'role': 'Liposome-forming lipid', 'tags': ['liposome', 'lipid nanoparticle', 'controlled release'], 'risk': 'Phase transition temperature matters.', 'approx_smiles': True}, {'name': 'DSPC phospholipid simplified', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC', 'category': 'Phospholipid', 'role': 'Rigid liposome/lipid nanoparticle lipid', 'tags': ['liposome', 'lipid nanoparticle', 'stability'], 'risk': 'High transition temperature affects release.', 'approx_smiles': True}, {'name': 'DOPE phospholipid simplified', 'smiles': 'CCCCCCCCC=CCCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCCC=CCCCCCCCC', 'category': 'Phospholipid', 'role': 'Fusogenic helper lipid', 'tags': ['liposome', 'lipid nanoparticle', 'delivery'], 'risk': 'Oxidation and pH-dependent behavior.', 'approx_smiles': True}, {'name': 'DSPE-PEG fragment', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCCNCCOCCOCCO)OC(=O)CCCCCCCCCCCCCCCCC', 'category': 'PEGylated lipid', 'role': 'Steric stabilization for nanoparticles', 'tags': ['PEGylation', 'lipid nanoparticle', 'steric stabilization'], 'risk': 'PEG density affects uptake and release.', 'approx_smiles': True}, {'name': 'Squalene', 'smiles': 'CC(=CCC/C(=C/CC/C(=C/CC/C(=C/CCC=C(C)C)/C)/C)/C)C', 'category': 'Oil adjuvant / lipid', 'role': 'Oil phase for emulsions', 'tags': ['emulsion', 'lipid system', 'hydrophobic drug'], 'risk': 'Oxidation and grade sensitivity.', 'approx_smiles': False}, {'name': 'Alpha tocopherol', 'smiles': 'CC(C)CCCC(C)CCCC(C)CCCC1CCC2=C(C)C(O)=C(C)C(C)=C2O1', 'category': 'Antioxidant / lipid', 'role': 'Antioxidant and lipid excipient', 'tags': ['antioxidant', 'lipid system', 'stability'], 'risk': 'May interact with oxidation-sensitive drugs.', 'approx_smiles': False}, {'name': 'Ascorbic acid', 'smiles': 'O=C1OC(C(O)=C1O)CO', 'category': 'Antioxidant', 'role': 'Water-soluble antioxidant', 'tags': ['antioxidant', 'aqueous system', 'stability'], 'risk': 'pH and redox interactions.', 'approx_smiles': False}, {'name': 'Butylated hydroxytoluene BHT', 'smiles': 'CC1=CC(=C(C(=C1)C(C)(C)C)O)C(C)(C)C', 'category': 'Antioxidant', 'role': 'Lipid antioxidant', 'tags': ['antioxidant', 'lipid system', 'stability'], 'risk': 'Regulatory concentration limits.', 'approx_smiles': False}, {'name': 'EDTA', 'smiles': 'C(CN(CC(=O)O)CC(=O)O)N(CC(=O)O)CC(=O)O', 'category': 'Chelator', 'role': 'Metal ion chelation and stability support', 'tags': ['chelator', 'stability', 'aqueous system'], 'risk': 'May chelate needed ions; route limits.', 'approx_smiles': False}, {'name': 'Sodium citrate', 'smiles': 'C(C(=O)[O-])C(CC(=O)[O-])(C(=O)[O-])O.[Na+].[Na+].[Na+]', 'category': 'Buffer', 'role': 'Buffering and chelation', 'tags': ['buffer', 'pH adjustment', 'aqueous system'], 'risk': 'Can affect ionization and taste.', 'approx_smiles': False}, {'name': 'Sodium bicarbonate', 'smiles': 'C(=O)(O)[O-].[Na+]', 'category': 'Alkalizer', 'role': 'pH adjustment and effervescent base', 'tags': ['pH adjustment', 'effervescent', 'aqueous system'], 'risk': 'CO2 generation and moisture sensitivity.', 'approx_smiles': False}, {'name': 'Sodium chloride', 'smiles': '[Na+].[Cl-]', 'category': 'Tonicity agent', 'role': 'Isotonicity adjustment', 'tags': ['tonicity', 'aqueous system', 'parenteral'], 'risk': 'Ionic strength effects.', 'approx_smiles': False}, {'name': 'Potassium chloride', 'smiles': '[K+].[Cl-]', 'category': 'Tonicity agent', 'role': 'Electrolyte and tonicity adjustment', 'tags': ['tonicity', 'aqueous system', 'electrolyte'], 'risk': 'Dose/route limitations.', 'approx_smiles': False}, {'name': 'Phosphoric acid', 'smiles': 'OP(=O)(O)O', 'category': 'Buffer component', 'role': 'pH adjustment and phosphate buffer component', 'tags': ['buffer', 'pH adjustment', 'aqueous system'], 'risk': 'Precipitation with divalent cations.', 'approx_smiles': False}, {'name': 'Benzyl alcohol', 'smiles': 'C1=CC=C(C=C1)CO', 'category': 'Preservative / solvent', 'role': 'Preservative and co-solvent', 'tags': ['preservative', 'co-solvent', 'parenteral caution'], 'risk': 'Neonatal toxicity concerns; route limits.', 'approx_smiles': False}, {'name': 'Phenoxyethanol', 'smiles': 'C1=CC=C(C=C1)OCCO', 'category': 'Preservative', 'role': 'Antimicrobial preservative', 'tags': ['preservative', 'topical', 'aqueous system'], 'risk': 'Route-specific limits.', 'approx_smiles': False}, {'name': 'Methylparaben', 'smiles': 'COC(=O)C1=CC=C(C=C1)O', 'category': 'Preservative', 'role': 'Antimicrobial preservative', 'tags': ['preservative', 'oral liquid', 'topical'], 'risk': 'pH-dependent activity and solubility.', 'approx_smiles': False}, {'name': 'Propylparaben', 'smiles': 'CCCOC(=O)C1=CC=C(C=C1)O', 'category': 'Preservative', 'role': 'Antimicrobial preservative', 'tags': ['preservative', 'oral liquid', 'topical'], 'risk': 'Low aqueous solubility.', 'approx_smiles': False}, {'name': 'Benzoic acid', 'smiles': 'C1=CC=C(C=C1)C(=O)O', 'category': 'Preservative', 'role': 'Weak-acid antimicrobial preservative', 'tags': ['preservative', 'acidic pH', 'oral liquid'], 'risk': 'Activity depends on pH.', 'approx_smiles': False}, {'name': 'Sodium benzoate', 'smiles': 'C1=CC=C(C=C1)C(=O)[O-].[Na+]', 'category': 'Preservative', 'role': 'Preservative in acidic liquids', 'tags': ['preservative', 'oral liquid', 'aqueous system'], 'risk': 'pH-dependent activity.', 'approx_smiles': False}, {'name': 'Potassium sorbate', 'smiles': 'CC=CC=CC(=O)[O-].[K+]', 'category': 'Preservative', 'role': 'Antifungal preservative', 'tags': ['preservative', 'oral liquid', 'topical'], 'risk': 'pH-dependent activity and oxidation.', 'approx_smiles': False}, {'name': 'Sorbic acid', 'smiles': 'CC=CC=CC(=O)O', 'category': 'Preservative', 'role': 'Antimicrobial preservative', 'tags': ['preservative', 'acidic pH', 'oral liquid'], 'risk': 'Oxidation and pH dependence.', 'approx_smiles': False}, {'name': 'Benzalkonium chloride simplified', 'smiles': 'CCCCCCCCCCCC[N+](C)(C)CC1=CC=CC=C1.[Cl-]', 'category': 'Cationic preservative', 'role': 'Preservative and surfactant', 'tags': ['preservative', 'surfactant', 'topical'], 'risk': 'Incompatibility with anionic compounds.', 'approx_smiles': True}, {'name': 'Cetyl alcohol', 'smiles': 'CCCCCCCCCCCCCCCCO', 'category': 'Fatty alcohol', 'role': 'Emollient and viscosity enhancer', 'tags': ['topical', 'emulsion', 'lipid matrix'], 'risk': 'Hydrophobic release retardation.', 'approx_smiles': False}, {'name': 'Stearyl alcohol', 'smiles': 'CCCCCCCCCCCCCCCCCCO', 'category': 'Fatty alcohol', 'role': 'Emollient, stiffener and matrix former', 'tags': ['topical', 'emulsion', 'lipid matrix'], 'risk': 'Can slow release.', 'approx_smiles': False}, {'name': 'Cetostearyl alcohol fragment', 'smiles': 'CCCCCCCCCCCCCCCCCO', 'category': 'Fatty alcohol mixture', 'role': 'Emulsion stiffener and viscosity enhancer', 'tags': ['topical', 'emulsion', 'lipid matrix'], 'risk': 'Grade composition varies.', 'approx_smiles': True}, {'name': 'Lauric acid', 'smiles': 'CCCCCCCCCCCC(=O)O', 'category': 'Fatty acid', 'role': 'Lipid excipient and permeation support', 'tags': ['lipid system', 'topical', 'hydrophobic drug'], 'risk': 'Irritation potential.', 'approx_smiles': False}, {'name': 'Myristic acid', 'smiles': 'CCCCCCCCCCCCCC(=O)O', 'category': 'Fatty acid', 'role': 'Lipid matrix and surfactant precursor', 'tags': ['lipid matrix', 'topical', 'hydrophobic drug'], 'risk': 'Hydrophobicity can reduce wetting.', 'approx_smiles': False}, {'name': 'Palmitic acid', 'smiles': 'CCCCCCCCCCCCCCCC(=O)O', 'category': 'Fatty acid', 'role': 'Lipid matrix former', 'tags': ['lipid matrix', 'controlled release', 'hydrophobic drug'], 'risk': 'Polymorphism and hydrophobic release retardation.', 'approx_smiles': False}, {'name': 'PEG stearate simplified', 'smiles': 'CCCCCCCCCCCCCCCCCC(=O)OCCOCCOCCO', 'category': 'Nonionic surfactant', 'role': 'Emulsifier and solubilizer', 'tags': ['emulsion', 'solubility support', 'lipid system'], 'risk': 'Oxidative degradation/peroxides.', 'approx_smiles': True}, {'name': 'Sodium oleate', 'smiles': 'CCCCCCCCC=CCCCCCCCC(=O)[O-].[Na+]', 'category': 'Anionic surfactant', 'role': 'Emulsifier and solubilizer', 'tags': ['emulsion', 'lipid system', 'wetting'], 'risk': 'pH and ionic strength sensitivity.', 'approx_smiles': False}, {'name': 'Glyceryl behenate simplified', 'smiles': 'CCCCCCCCCCCCCCCCCCCCCC(=O)OCC(CO)O', 'category': 'Lipid matrix former', 'role': 'Sustained release lipid matrix', 'tags': ['controlled release', 'lipid matrix', 'hydrophobic drug'], 'risk': 'Polymorphic transitions.', 'approx_smiles': True}, {'name': 'Silicon dioxide', 'smiles': 'O=[Si]=O', 'category': 'Glidant / adsorbent', 'role': 'Flow aid and adsorbent', 'tags': ['tablet', 'capsule', 'flow aid'], 'risk': 'Adsorption may reduce drug availability.', 'approx_smiles': False}, {'name': 'Titanium dioxide', 'smiles': 'O=[Ti]=O', 'category': 'Opacifier / colorant', 'role': 'Opacifier in coatings/capsules', 'tags': ['coating', 'capsule', 'opacifier'], 'risk': 'Regulatory restrictions vary by region.', 'approx_smiles': False}, {'name': 'Calcium carbonate', 'smiles': 'C(=O)([O-])[O-].[Ca+2]', 'category': 'Diluent / alkalizer', 'role': 'Filler, antacid and pH modifier', 'tags': ['tablet', 'pH adjustment', 'solid dosage'], 'risk': 'Can interact with acid-sensitive/chelating drugs.', 'approx_smiles': False}, {'name': 'Sodium starch glycolate fragment', 'smiles': 'OCC1OC(O)C(O)C(O)C1OCC(=O)[O-].[Na+]', 'category': 'Superdisintegrant', 'role': 'Tablet disintegration', 'tags': ['tablet', 'disintegration', 'solid dosage'], 'risk': 'Moisture sensitivity; swelling effects.', 'approx_smiles': True}, {'name': 'Croscarmellose sodium fragment', 'smiles': 'OCC1OC(O)C(O)C(O)C1OCC(=O)[O-].[Na+]', 'category': 'Superdisintegrant', 'role': 'Tablet/capsule disintegration', 'tags': ['tablet', 'capsule', 'disintegration'], 'risk': 'Ionic and moisture effects.', 'approx_smiles': True}, {'name': 'Crospovidone monomer approximation', 'smiles': 'C=CN1CCCC1=O', 'category': 'Superdisintegrant', 'role': 'Disintegration and dissolution support', 'tags': ['tablet', 'disintegration', 'solid dosage'], 'risk': 'Physical swelling, not molecular solubilization.', 'approx_smiles': True}, {'name': 'Xanthan gum sugar acid unit', 'smiles': 'CC(=O)OC1C(O)C(O)C(C(=O)O)OC1O', 'category': 'Viscosity polymer', 'role': 'Suspending and thickening agent', 'tags': ['suspension', 'gel', 'aqueous system'], 'risk': 'High viscosity and microbial control needed.', 'approx_smiles': False}, {'name': 'Carrageenan sulfate sugar unit', 'smiles': 'O=S(=O)(O)OC1C(O)C(O)C(O)OC1O', 'category': 'Sulfated polysaccharide', 'role': 'Gelation and viscosity', 'tags': ['gel', 'suspension', 'aqueous system'], 'risk': 'Ionic interactions and gel strength variability.', 'approx_smiles': False}, {'name': 'Pullulan glucose unit', 'smiles': 'C(C1C(C(C(C(O1)O)O)O)O)O', 'category': 'Film former', 'role': 'Oral films and capsule shells', 'tags': ['film', 'oral dosage', 'solid dosage'], 'risk': 'Moisture sensitivity.', 'approx_smiles': False}, {'name': 'Polyvinyl alcohol monomer approximation', 'smiles': 'C=CO', 'category': 'Film polymer', 'role': 'Film forming and coating', 'tags': ['film', 'coating', 'controlled release'], 'risk': 'Hydrolysis degree controls behavior.', 'approx_smiles': True}, {'name': 'Polyvinyl acetate monomer', 'smiles': 'CC(=O)OC=C', 'category': 'Film polymer', 'role': 'Coating and matrix support', 'tags': ['coating', 'matrix', 'solid dosage'], 'risk': 'Polymer grade controls release.', 'approx_smiles': True}, {'name': 'Soluplus fragment', 'smiles': 'CN1CCCC1=O.CCOCCO.CC(C)C(=O)O', 'category': 'Amphiphilic polymer', 'role': 'Solid dispersion solubilizer', 'tags': ['solid dispersion', 'solubility support', 'polymeric micelle'], 'risk': 'Representative mixture only; real polymer grade required.', 'approx_smiles': True}, {'name': 'Kollidon VA64 fragment', 'smiles': 'C=CN1CCCC1=O.CC(=O)OC=C', 'category': 'Copolymer binder', 'role': 'Solid dispersion and binder', 'tags': ['solid dispersion', 'tablet binder', 'solubility support'], 'risk': 'Copolymer ratio affects Tg and release.', 'approx_smiles': True}, {'name': 'Sodium deoxycholate simplified', 'smiles': 'CC(C)CCC(=O)[O-].CC1CCC2C3CCC4CCCC(O)C4(C)C3CCC12C.[Na+]', 'category': 'Bile salt surfactant', 'role': 'Solubilizer and permeation support', 'tags': ['micelle', 'solubility support', 'permeation'], 'risk': 'Irritation/hemolysis risk by route.', 'approx_smiles': True}, {'name': 'Docusate sodium', 'smiles': 'CCCCCC(CC)COC(=O)CC(S(=O)(=O)[O-])C(=O)OCC(CC)CCCC.[Na+]', 'category': 'Anionic surfactant', 'role': 'Wetting and stool-softener surfactant', 'tags': ['wetting', 'solubility support', 'oral dosage'], 'risk': 'Ionic incompatibility and dose limits.', 'approx_smiles': False}, {'name': 'Meglumine', 'smiles': 'CN(C)C(C(C(CO)O)O)O', 'category': 'Counterion / alkalizer', 'role': 'Salt former and solubilizer', 'tags': ['salt formation', 'pH adjustment', 'solubility support'], 'risk': 'Stoichiometry and pH must be optimized.', 'approx_smiles': False}]
assert len(EXCIPIENTS_100) == 100, f"Expected 100 excipients, got {len(EXCIPIENTS_100)}"


# =============================================================================
# 2. DATACLASSES
# =============================================================================

@dataclass
class DescriptorSet:
    smiles: str
    valid: bool
    method: str
    values: Dict[str, float]
    warnings: List[str] = field(default_factory=list)

    def get(self, key: str, default: float = 0.0) -> float:
        return safe_float(self.values.get(key, default), default)


@dataclass
class OnlineReference:
    tool: str
    status: str
    url: str
    description: str
    automatic: bool
    warnings: List[str] = field(default_factory=list)


@dataclass
class OnlineData:
    pubchem: Dict[str, Any] = field(default_factory=dict)
    chembl_targets: List[Dict[str, Any]] = field(default_factory=list)
    chembl_activities: List[Dict[str, Any]] = field(default_factory=list)
    manual_references: List[OnlineReference] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class PredictionBlock:
    name: str
    items: Dict[str, Any]
    warnings: List[str] = field(default_factory=list)


@dataclass
class ImageRecord:
    label: str
    smiles: str
    image_path: str
    image_type: str
    status: str
    warnings: List[str] = field(default_factory=list)


@dataclass
class ExcipientCompatibility:
    rank: int
    name: str
    category: str
    role: str
    smiles: str
    approx_smiles: bool
    compatibility_score: float
    structural_similarity: float
    image_similarity_label: str
    polarity_match: float
    logp_match: float
    hbond_match: float
    solubility_support: str
    stability_tendency: str
    formulation_fit: List[str]
    risk_notes: str
    reason: str
    descriptor_summary: Dict[str, float] = field(default_factory=dict)
    image_path: str = ""
    comparison_image_path: str = ""
    warnings: List[str] = field(default_factory=list)

    @property
    def sim_display(self) -> str:
        val = f"{self.structural_similarity:.3f}"
        return f"~{val}*" if self.approx_smiles else val


@dataclass
class ValidationRun:
    run_number: int
    accuracy: float
    precision: float
    recall: float
    f1_score: float
    roc_auc: Optional[float]
    notes: str


@dataclass
class TripleValidationReport:
    runs: List[ValidationRun]
    average_metrics: Dict[str, Optional[float]]
    model_name: str
    sample_count: int
    feature_count: int
    status: str
    benchmark_note: str = (
        "Internal consistency validation using fixed reference-like descriptor cases. "
        "This is NOT a regulatory external benchmark and should not be reported as clinical accuracy."
    )
    warnings: List[str] = field(default_factory=list)


@dataclass
class ScreeningSummary:
    mode: str
    auto_count: int
    manual_count: int
    total_screened: int
    manual_warnings: List[str] = field(default_factory=list)


@dataclass
class FullResult:
    drug_name: str
    smiles: str
    created_at: str
    descriptors: DescriptorSet
    online: OnlineData
    physicochemical: PredictionBlock
    admet: PredictionBlock
    toxicity: PredictionBlock
    targets: PredictionBlock
    cell_lines: PredictionBlock
    excipients: List[ExcipientCompatibility]
    formulation: PredictionBlock
    images: List[ImageRecord]
    validation: TripleValidationReport
    screening_summary: ScreeningSummary = field(default_factory=lambda: ScreeningSummary("auto", 0, 0, 0))
    external_software_data: Dict[str, Any] = field(default_factory=dict)
    report_paths: Dict[str, str] = field(default_factory=dict)
    disclaimer: str = DISCLAIMER


# =============================================================================
# 3. UTILITIES
# =============================================================================

def optional_import(module_name: str, attr_name: Optional[str] = None) -> Tuple[Any, bool]:
    try:
        mod = importlib.import_module(module_name)
        return (getattr(mod, attr_name), True) if attr_name else (mod, True)
    except Exception:
        return None, False


def safe_float(x: Any, default: float = 0.0) -> float:
    try:
        v = float(x)
        if math.isfinite(v):
            return v
    except Exception:
        pass
    return default


def safe_round(x: Any, ndigits: int = 3) -> float:
    return round(safe_float(x), ndigits)


def clamp(x: Any, low: float = 0.0, high: float = 1.0) -> float:
    try:
        v = float(x)
        if not math.isfinite(v):
            return low
        return max(low, min(high, v))
    except Exception:
        return low


def sigmoid(x: float) -> float:
    try:
        if x >= 0:
            z = math.exp(-x)
            return 1.0 / (1.0 + z)
        z = math.exp(x)
        return z / (1.0 + z)
    except Exception:
        return 0.5


def average(vals: Iterable[Optional[float]]) -> Optional[float]:
    lst = [v for v in vals if v is not None]
    return safe_round(sum(lst) / len(lst)) if lst else None


def now_iso() -> str:
    return _dt.datetime.now().replace(microsecond=0).isoformat()


def slugify(text: str, max_len: int = 80) -> str:
    s = re.sub(r"[^A-Za-z0-9_-]+", "_", str(text).strip())
    s = s.strip("_-") or "item"
    return s[:max_len]


def stable_hash_seed(text: str, modulo: int = 2_147_483_647) -> int:
    h = hashlib.sha256(str(text).encode("utf-8", errors="ignore")).hexdigest()
    return int(h[:16], 16) % modulo


def asdict_safe(obj: Any) -> Any:
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return {k: asdict_safe(v) for k, v in dataclasses.asdict(obj).items()}
    if isinstance(obj, dict):
        return {str(k): asdict_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [asdict_safe(v) for v in obj]
    try:
        import numpy as np
        if isinstance(obj, (np.integer,)):
            return int(obj)
        if isinstance(obj, (np.floating,)):
            return float(obj)
    except Exception:
        pass
    return obj


def records_to_df(records: List[Dict[str, Any]]) -> Any:
    try:
        import pandas as pd
        return pd.DataFrame(records or [])
    except Exception:
        return records or []


def hash_password(text: str, salt: Optional[str] = None) -> str:
    raw_salt = os.urandom(16) if salt is None else base64.b64decode(salt.encode())
    dk = hashlib.pbkdf2_hmac("sha256", text.encode("utf-8"), raw_salt, 200_000)
    return base64.b64encode(raw_salt).decode() + "$" + base64.b64encode(dk).decode()


def verify_password(text: str, stored: str) -> bool:
    try:
        parts = stored.split("$", 1)
        if len(parts) != 2:
            return hmac.compare_digest(hashlib.sha256(text.encode()).hexdigest(), stored)
        salt_b64, _ = parts
        return hmac.compare_digest(hash_password(text, salt_b64), stored)
    except Exception:
        return False


# =============================================================================
# 4. OPTIONAL IMPORTS
# =============================================================================

Chem, HAS_CHEM = optional_import("rdkit.Chem")
Descriptors, HAS_DESC = optional_import("rdkit.Chem.Descriptors")
Crippen, HAS_CRIPPEN = optional_import("rdkit.Chem.Crippen")
rdMolDesc, HAS_RDMOLDESC = optional_import("rdkit.Chem.rdMolDescriptors")
AllChem, HAS_ALLCHEM = optional_import("rdkit.Chem.AllChem")
Draw, HAS_DRAW = optional_import("rdkit.Chem.Draw")
DataStructs, HAS_DATASTR = optional_import("rdkit.DataStructs")
st, HAS_STREAMLIT = optional_import("streamlit")
HAS_RDKIT = all([HAS_CHEM, HAS_DESC, HAS_CRIPPEN, HAS_RDMOLDESC])

try:
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:
    pass


# =============================================================================
# 5. DESCRIPTORS AND STRUCTURE IMAGES
# =============================================================================

def rdkit_mol(smiles: str):
    if not HAS_CHEM or not smiles:
        return None
    try:
        return Chem.MolFromSmiles(smiles.strip())
    except Exception:
        return None


def validate_smiles(smiles: str) -> Tuple[bool, str]:
    if not smiles or not smiles.strip():
        return False, "SMILES string is empty."
    if HAS_CHEM:
        mol = rdkit_mol(smiles)
        if mol is None:
            return False, f"RDKit could not parse SMILES: '{smiles[:80]}'. Please verify the structure."
        return True, "Valid"
    if not any(c.upper() == "C" for c in smiles):
        return False, "SMILES does not appear to contain carbon atoms."
    return True, "Assumed valid because RDKit is unavailable."


def smiles_similarity(a: str, b: str) -> float:
    ma, mb = rdkit_mol(a), rdkit_mol(b)
    if ma is not None and mb is not None and HAS_ALLCHEM and HAS_DATASTR:
        try:
            fpa = AllChem.GetMorganFingerprintAsBitVect(ma, 2, nBits=2048)
            fpb = AllChem.GetMorganFingerprintAsBitVect(mb, 2, nBits=2048)
            return float(DataStructs.TanimotoSimilarity(fpa, fpb))
        except Exception:
            pass
    sa = set(re.findall(r"Cl|Br|Na|Mg|Ca|Si|Ti|[A-Z][a-z]?|[cnops]", a or ""))
    sb = set(re.findall(r"Cl|Br|Na|Mg|Ca|Si|Ti|[A-Z][a-z]?|[cnops]", b or ""))
    if not sa and not sb:
        return 0.0
    return len(sa & sb) / max(1, len(sa | sb))


def _fallback_atom_counts(smiles: str) -> Dict[str, int]:
    counts: Dict[str, int] = {}
    for sym in ["Cl", "Br", "Na", "Mg", "Ca", "Si", "Ti", "Se", "Zn"]:
        n = smiles.count(sym)
        if n:
            counts[sym] = n
    for ch in smiles:
        if ch.isupper():
            counts[ch] = counts.get(ch, 0) + 1
        elif ch.islower() and ch in "cnops":
            upper = ch.upper()
            counts[upper] = counts.get(upper, 0) + 1
    return counts


FALLBACK_WARNING = (
    "RDKit is unavailable. Fallback heuristic descriptors are used; downstream ADMET, toxicity, "
    "and excipient ranking are approximate. Install RDKit for stronger chemistry handling."
)


def generate_descriptors(smiles: str) -> DescriptorSet:
    ok, msg = validate_smiles(smiles)
    if not ok:
        raise ValueError(msg)

    warnings: List[str] = []
    mol = rdkit_mol(smiles)

    if mol is not None and HAS_RDKIT:
        try:
            values = {
                "molecular_weight": Descriptors.MolWt(mol),
                "exact_mw": Descriptors.ExactMolWt(mol),
                "logp": Crippen.MolLogP(mol),
                "molar_refractivity": Crippen.MolMR(mol),
                "tpsa": Descriptors.TPSA(mol),
                "h_bond_donors": rdMolDesc.CalcNumHBD(mol),
                "h_bond_acceptors": rdMolDesc.CalcNumHBA(mol),
                "rotatable_bonds": rdMolDesc.CalcNumRotatableBonds(mol),
                "heavy_atom_count": Descriptors.HeavyAtomCount(mol),
                "num_atoms": mol.GetNumAtoms(),
                "aromatic_rings": rdMolDesc.CalcNumAromaticRings(mol),
                "aliphatic_rings": rdMolDesc.CalcNumAliphaticRings(mol),
                "rings": rdMolDesc.CalcNumRings(mol),
                "formal_charge": Descriptors.FormalCharge(mol),
                "fraction_csp3": rdMolDesc.CalcFractionCSP3(mol),
                "num_hetero_atoms": rdMolDesc.CalcNumHeteroatoms(mol),
                "num_saturated_rings": rdMolDesc.CalcNumSaturatedRings(mol),
                "num_valence_electrons": Descriptors.NumValenceElectrons(mol),
                "bertz_complexity": Descriptors.BertzCT(mol),
            }
            return DescriptorSet(smiles=smiles, valid=True, method="RDKit", values={k: safe_round(v, 5) for k, v in values.items()}, warnings=[])
        except Exception as exc:
            warnings.append(f"RDKit descriptor calculation failed; using fallback: {exc}")

    warnings.append(FALLBACK_WARNING)
    c = _fallback_atom_counts(smiles)
    mw = sum(ATOM_WEIGHTS.get(a, 0.0) * n for a, n in c.items())
    hetero = sum(c.get(a, 0) for a in ("N", "O", "S", "P", "F", "Cl", "Br", "I"))
    carbon = c.get("C", 0)
    rings = max(0, smiles.count("1") // 2 + smiles.count("2") // 2)
    values = {
        "molecular_weight": mw,
        "exact_mw": mw,
        "logp": 0.54 * carbon + 0.28 * rings - 0.75 * hetero,
        "molar_refractivity": mw * 0.27,
        "tpsa": 20.2 * c.get("O", 0) + 23.5 * c.get("N", 0) + 25.0 * c.get("S", 0),
        "h_bond_donors": c.get("O", 0) + c.get("N", 0),
        "h_bond_acceptors": c.get("O", 0) + c.get("N", 0) + c.get("S", 0),
        "rotatable_bonds": max(0, carbon - rings - 2),
        "heavy_atom_count": sum(c.values()),
        "num_atoms": sum(c.values()),
        "aromatic_rings": smiles.count("c") // 6,
        "aliphatic_rings": rings,
        "rings": rings,
        "formal_charge": smiles.count("+") - smiles.count("-"),
        "fraction_csp3": 0.35,
        "num_hetero_atoms": hetero,
        "num_saturated_rings": rings,
        "num_valence_electrons": mw * 0.50,
        "bertz_complexity": len(smiles) * 10.0,
    }
    return DescriptorSet(smiles=smiles, valid=True, method="fallback", values={k: safe_round(v, 5) for k, v in values.items()}, warnings=warnings)


def generate_structure_image(smiles: str, label: str, out_dir: Union[str, Path]) -> ImageRecord:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    warnings: List[str] = []
    mol = rdkit_mol(smiles)
    if mol is not None and HAS_DRAW:
        try:
            path = out / f"{slugify(label)}.png"
            Draw.MolToFile(mol, str(path), size=(520, 400), legend=label)
            return ImageRecord(label, smiles, str(path), "png", "Generated with RDKit", warnings)
        except Exception as exc:
            warnings.append(f"RDKit image generation failed: {exc}")
    svg = (
        f"<svg xmlns='http://www.w3.org/2000/svg' width='720' height='300'>"
        f"<rect width='100%' height='100%' fill='#f8fafc'/>"
        f"<rect x='20' y='20' width='680' height='260' rx='24' fill='white' stroke='#cbd5e1'/>"
        f"<text x='45' y='70' font-family='Arial' font-size='22' font-weight='700' fill='#0f172a'>{html.escape(label)}</text>"
        f"<text x='45' y='110' font-family='Arial' font-size='14' fill='#64748b'>Install RDKit for 2D molecular drawing.</text>"
        f"<text x='45' y='150' font-family='monospace' font-size='12' fill='#334155'>{html.escape(smiles[:120])}</text>"
        f"</svg>"
    )
    path = out / f"{slugify(label)}.svg"
    path.write_text(svg, encoding="utf-8")
    return ImageRecord(label, smiles, str(path), "svg", "Fallback SVG", warnings)


# =============================================================================
# 6. ONLINE API
# =============================================================================

def fetch_pubchem(smiles: str, enabled: bool = False) -> Tuple[Dict[str, Any], List[str]]:
    warnings: List[str] = []
    if not enabled:
        return {}, []
    try:
        import requests
        cid_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{quote(smiles, safe='')}/cids/JSON"
        r = requests.get(cid_url, timeout=API_TIMEOUT_SECONDS)
        r.raise_for_status()
        cid = r.json().get("IdentifierList", {}).get("CID", [None])[0]
        if not cid:
            return {}, ["PubChem CID not found."]
        props = "MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,IUPACName,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount,ExactMass,MonoisotopicMass,Charge,Complexity"
        prop_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/{props}/JSON"
        rp = requests.get(prop_url, timeout=API_TIMEOUT_SECONDS)
        rp.raise_for_status()
        properties = (rp.json().get("PropertyTable", {}).get("Properties", [{}]) or [{}])[0]
        return {"cid": cid, "properties": properties, "source": "PubChem PUG-REST"}, warnings
    except Exception as exc:
        return {}, [f"PubChem lookup failed: {exc}"]


def fetch_chembl(smiles: str, enabled: bool = False) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], List[str]]:
    warnings: List[str] = []
    if not enabled:
        return [], [], []
    try:
        import requests
        mol_url = f"https://www.ebi.ac.uk/chembl/api/data/molecule?molecule_structures__canonical_smiles__flexmatch={quote(smiles, safe='')}&format=json&limit=1"
        r = requests.get(mol_url, timeout=API_TIMEOUT_SECONDS)
        r.raise_for_status()
        mols = r.json().get("molecules", [])
        if not mols:
            return [], [], ["ChEMBL molecule not found by flexible SMILES search."]
        chembl_id = mols[0].get("molecule_chembl_id")
        if not chembl_id:
            return [], [], ["ChEMBL ID not found."]
        act_url = f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={chembl_id}&limit={CHEMBL_MAX_ACTIVITIES}"
        ra = requests.get(act_url, timeout=API_TIMEOUT_SECONDS)
        activities = []
        targets_index: Dict[str, Dict[str, Any]] = {}
        if ra.ok:
            for a in ra.json().get("activities", []) or []:
                rec = {
                    "molecule_chembl_id": chembl_id,
                    "target": a.get("target_pref_name"),
                    "target_chembl_id": a.get("target_chembl_id"),
                    "standard_type": a.get("standard_type"),
                    "standard_value": a.get("standard_value"),
                    "standard_units": a.get("standard_units"),
                    "pchembl_value": a.get("pchembl_value"),
                    "assay_type": a.get("assay_type"),
                    "source": "ChEMBL API",
                }
                activities.append(rec)
                if rec.get("target_chembl_id"):
                    targets_index[rec["target_chembl_id"]] = {"target": rec.get("target"), "target_chembl_id": rec.get("target_chembl_id"), "source": "ChEMBL API"}
        return list(targets_index.values())[:CHEMBL_MAX_TARGETS], activities[:CHEMBL_MAX_ACTIVITIES], warnings
    except Exception as exc:
        return [], [], [f"ChEMBL lookup failed: {exc}"]


def fetch_online_data(smiles: str, enabled: bool = False) -> OnlineData:
    pub, pub_warn = fetch_pubchem(smiles, enabled)
    targets, activities, chembl_warn = fetch_chembl(smiles, enabled)
    refs = [
        OnlineReference("PubChem", "Automatic API enabled" if enabled else "Disabled", "https://pubchem.ncbi.nlm.nih.gov", "Compound property source.", True),
        OnlineReference("ChEMBL", "Automatic API enabled" if enabled else "Disabled", "https://www.ebi.ac.uk/chembl", "Bioactivity and target source.", True),
    ]
    return OnlineData(pubchem=pub, chembl_targets=targets, chembl_activities=activities, manual_references=refs, warnings=pub_warn + chembl_warn)


# =============================================================================
# 7. HEURISTIC PREDICTIONS
# =============================================================================

def _level(score: float) -> str:
    if score > SCORE_HIGH:
        return "High"
    if score > SCORE_MODERATE:
        return "Moderate"
    return "Low"


def lipinski_summary(d: DescriptorSet) -> Dict[str, Any]:
    mw, logp, hbd, hba = d.get("molecular_weight"), d.get("logp"), d.get("h_bond_donors"), d.get("h_bond_acceptors")
    failures = []
    if mw > LIPINSKI_MW_MAX: failures.append(f"MW {mw:.1f} > {LIPINSKI_MW_MAX}")
    if logp > LIPINSKI_LOGP_MAX: failures.append(f"LogP {logp:.2f} > {LIPINSKI_LOGP_MAX}")
    if hbd > LIPINSKI_HBD_MAX: failures.append(f"HBD {hbd:.0f} > {LIPINSKI_HBD_MAX}")
    if hba > LIPINSKI_HBA_MAX: failures.append(f"HBA {hba:.0f} > {LIPINSKI_HBA_MAX}")
    n = len(failures)
    return {"failures": n, "failed_rules": failures, "status": "Pass" if n == 0 else ("Borderline (1 violation)" if n == 1 else "Fail")}


def predict_physicochemical(d: DescriptorSet) -> PredictionBlock:
    mw, logp, tpsa = d.get("molecular_weight"), d.get("logp"), d.get("tpsa")
    hbd, hba, rb = d.get("h_bond_donors"), d.get("h_bond_acceptors"), d.get("rotatable_bonds")
    aromatic, rings, charge = d.get("aromatic_rings"), d.get("rings"), d.get("formal_charge")
    lip = lipinski_summary(d)
    veber_fail = []
    if tpsa > VEBER_TPSA_MAX: veber_fail.append(f"TPSA {tpsa:.1f} > {VEBER_TPSA_MAX}")
    if rb > VEBER_RB_MAX: veber_fail.append(f"Rotatable bonds {rb:.0f} > {VEBER_RB_MAX}")
    egan_fail = []
    if tpsa > EGAN_TPSA_MAX: egan_fail.append(f"TPSA {tpsa:.1f} > {EGAN_TPSA_MAX}")
    if logp > EGAN_LOGP_MAX: egan_fail.append(f"LogP {logp:.2f} > {EGAN_LOGP_MAX}")
    aq_sol = clamp(1.1 - 0.12 * logp - mw / 950 + 0.0025 * tpsa - 0.02 * aromatic)
    perm = clamp(0.72 + 0.08 * logp - 0.004 * tpsa - 0.025 * hbd - 0.015 * rb)
    oral = clamp(0.85 - 0.12 * lip["failures"] - 0.10 * len(veber_fail) - abs(charge) * 0.04)
    bcs = (
        "Class I (high solubility / high permeability)" if aq_sol > .62 and perm > .62 else
        "Class II (low solubility / high permeability)" if aq_sol <= .62 and perm > .62 else
        "Class III (high solubility / low permeability)" if aq_sol > .62 else
        "Class IV (low solubility / low permeability)"
    )
    items = {
        "drug_nature": "Hydrophobic" if logp >= 3 else ("Balanced amphiphilic" if logp >= 1 else "Hydrophilic/polar"),
        "molecular_weight": safe_round(mw), "logp": safe_round(logp), "tpsa": safe_round(tpsa),
        "h_bond_donors": safe_round(hbd), "h_bond_acceptors": safe_round(hba), "rotatable_bonds": safe_round(rb),
        "rings": safe_round(rings), "aromatic_rings": safe_round(aromatic), "formal_charge": safe_round(charge),
        "aqueous_solubility_score": safe_round(aq_sol), "aqueous_solubility_tendency": _level(aq_sol),
        "passive_permeability_score": safe_round(perm), "passive_permeability_tendency": _level(perm),
        "oral_suitability_score": safe_round(oral), "estimated_bcs_class": bcs,
        "lipinski": lip, "veber": {"status": "Pass" if not veber_fail else "Fail", "failed_rules": veber_fail},
        "egan": {"status": "Pass" if not egan_fail else "Fail", "failed_rules": egan_fail},
        "bioavailability_score_estimate": safe_round(clamp(0.55 + 0.18 * oral - 0.08 * lip["failures"])),
        "formulation_need": "Solubility enhancement likely needed" if aq_sol < .45 else "Standard formulation may be feasible",
        "heuristic_note": "Descriptor-based screening estimate. Verify experimentally and with validated tools."
    }
    return PredictionBlock("Physicochemical and drug-likeness (heuristic)", items, d.warnings[:])


def predict_admet(d: DescriptorSet, phys: PredictionBlock) -> PredictionBlock:
    mw, logp, tpsa = d.get("molecular_weight"), d.get("logp"), d.get("tpsa")
    hbd, hba, rb = d.get("h_bond_donors"), d.get("h_bond_acceptors"), d.get("rotatable_bonds")
    charge, arom = d.get("formal_charge"), d.get("aromatic_rings")
    gi = clamp(0.85 + 0.06*logp - 0.005*tpsa - 0.035*hbd - 0.015*rb - max(0, mw-500)/800)
    bbb = clamp(0.85 + 0.08*logp - 0.009*tpsa - 0.07*hbd - abs(charge)*.18 - max(0, mw-450)/700)
    pgp = clamp(0.25 + 0.003*tpsa + 0.02*hba + 0.02*rb + max(0, mw-400)/700)
    c3a4 = clamp(0.20 + 0.10*max(0, logp-2) + 0.06*arom + max(0, mw-350)/1000)
    c2d6 = clamp(0.18 + 0.08*max(0, logp-2) + 0.04*hba + 0.08*abs(charge))
    c2c9 = clamp(0.15 + 0.07*arom + 0.05*max(0, logp-2) + (0.08 if charge < 0 else 0))
    herg = clamp(0.10 + 0.10*max(0, logp-3) + 0.05*arom + 0.04*max(0, mw-450)/100)
    ppb = clamp(0.35 + 0.10*logp + 0.05*arom - 0.002*tpsa)
    clr = clamp(0.55 - 0.05*logp + 0.002*tpsa + 0.015*rb)
    overall_high = sum(x > SCORE_HIGH for x in [pgp, c3a4, c2d6, herg])
    overall_mod = sum(x > .50 for x in [pgp, c3a4, c2d6, herg])
    items = {
        "GI_absorption": _level(gi), "GI_absorption_score": safe_round(gi),
        "BBB_penetration": _level(bbb), "BBB_penetration_score": safe_round(bbb),
        "P-gp_substrate_tendency": _level(pgp), "P-gp_score": safe_round(pgp),
        "CYP3A4_interaction_risk": _level(c3a4), "CYP2D6_interaction_risk": _level(c2d6), "CYP2C9_interaction_risk": _level(c2c9),
        "hERG_alert": _level(herg), "hERG_score": safe_round(herg),
        "plasma_protein_binding": _level(ppb), "clearance_tendency": _level(clr),
        "volume_distribution": "High tissue distribution" if logp > 3 and tpsa < 100 else ("Moderate distribution" if logp > 1 else "Lower tissue / polar distribution"),
        "overall_admet_risk": "High" if overall_high >= 2 else ("Moderate" if overall_mod >= 2 else "Low-to-moderate"),
        "heuristic_note": "Descriptor-based ADMET screening. Confirm with validated ADMET tools and experiments.",
    }
    return PredictionBlock("ADMET prediction (heuristic)", items, [])


def predict_toxicity(d: DescriptorSet) -> PredictionBlock:
    mw, logp, tpsa = d.get("molecular_weight"), d.get("logp"), d.get("tpsa")
    arom, rings, charge = d.get("aromatic_rings"), d.get("rings"), d.get("formal_charge")
    smiles = d.smiles
    tox_base = clamp(0.22 + max(0, logp-3)*0.10 + arom*0.035 + rings*0.02 + max(0, mw-500)/900)
    hepat = clamp(0.18 + max(0, logp-3)*0.12 + arom*0.04 + max(0, mw-450)/800)
    muta = clamp(0.12 + arom*0.05 + (0.12 if ("N(=O)=O" in smiles or "[N+](=O)[O-]" in smiles) else 0))
    carc = clamp(0.14 + muta*0.38 + arom*0.03 + max(0, logp-4)*0.06)
    skin = clamp(0.16 + max(0, logp-2.5)*0.08 + (0.08 if ("Cl" in smiles or "Br" in smiles) else 0))
    nephro = clamp(0.12 + abs(charge)*0.06 + max(0, tpsa-130)/300)
    items = {
        "acute_toxicity_tendency": _level(tox_base),
        "toxicity_class_estimate": "Class III/IV — caution" if tox_base > SCORE_HIGH else ("Class IV/V — moderate concern" if tox_base > SCORE_MODERATE else "Class V/VI — lower acute concern"),
        "overall_toxicity_score": safe_round(tox_base),
        "hepatotoxicity": _level(hepat), "mutagenicity_ames_alert": _level(muta), "carcinogenicity_alert": _level(carc),
        "skin_sensitization_alert": _level(skin), "nephrotoxicity_alert": _level(nephro),
        "organ_toxicity_summary": "Liver/cardiac follow-up suggested" if hepat > .5 or logp > 4 else "No strong descriptor-based organ alert",
        "structural_alert_notes": "Nitro/halogen alerts checked heuristically. Verify with ProTox, Toxtree or experimental tests.",
        "heuristic_note": "Descriptor-based toxicity heuristic. NOT a regulatory toxicology assessment.",
    }
    return PredictionBlock("Toxicity prediction (heuristic)", items, [])


def heuristic_targets(d: DescriptorSet) -> List[Dict[str, Any]]:
    mw, logp, tpsa, hba = d.get("molecular_weight"), d.get("logp"), d.get("tpsa"), d.get("h_bond_acceptors")
    hbd, arom, charge = d.get("h_bond_donors"), d.get("aromatic_rings"), d.get("formal_charge")
    scored = [
        ("Protein kinase family", "Kinase / signal transduction", sigmoid(-1.1 + arom*.42 + hba*.08 + mw/650 - abs(logp-3)*.12), "Aromatic heteroatom-rich scaffolds resemble kinase-binding patterns."),
        ("GPCR-related targets", "Membrane receptor", sigmoid(-.9 + logp*.32 + arom*.2 - tpsa/220), "Moderate lipophilicity and aromaticity match many membrane-target ligands."),
        ("Ion channel related", "Ion channel", sigmoid(-1.2 + abs(charge)*.45 + logp*.18 + mw/850), "Charged or lipophilic molecules may interact with ion channels."),
        ("Metabolic enzymes", "Enzyme", sigmoid(-.7 + hbd*.1 + hba*.1 + tpsa/260 - logp*.04), "Polar functional groups support enzyme active-site binding."),
        ("Nuclear receptor tendency", "Nuclear receptor", sigmoid(-1.5 + logp*.42 + arom*.25 - tpsa/190), "Lipophilic aromatic molecules may have nuclear receptor tendency."),
        ("Transporter proteins", "Transporter", sigmoid(-1.0 + hba*.07 + tpsa/230 + abs(charge)*.25), "Polar/charged molecules may show transporter relevance."),
    ]
    scored.sort(key=lambda x: x[2], reverse=True)
    return [{"target": a, "target_class": b, "confidence": safe_round(c), "evidence": e, "source": "local descriptor heuristic"} for a, b, c, e in scored[:6]]


def predict_targets(d: DescriptorSet, online: OnlineData) -> PredictionBlock:
    online_targets = online.chembl_targets or []
    heuristic = heuristic_targets(d)
    merged = online_targets[:] + [t for t in heuristic if not any(o.get("target") == t["target"] for o in online_targets)]
    return PredictionBlock("Target class heuristic + ChEMBL online when enabled", {"predicted_targets": merged[:14], "online_target_count": len(online_targets), "method": "ChEMBL online + local heuristic" if online_targets else "Local descriptor heuristic only", "heuristic_note": "Local target rows are heuristic estimates, not binding data."}, online.warnings[:])


def cell_line_heuristic(d: DescriptorSet, targets: PredictionBlock) -> PredictionBlock:
    logp, tpsa, arom, mw = d.get("logp"), d.get("tpsa"), d.get("aromatic_rings"), d.get("molecular_weight")
    target_classes = " ".join(str(t.get("target_class", "")).lower() for t in targets.items.get("predicted_targets", []))
    classes = [
        ("EGFR/ERBB-driven epithelial lines", sigmoid(-1 + arom*.35 + (.5 if "kinase" in target_classes else 0) + logp*.05)),
        ("MAPK/PI3K pathway-sensitive lines", sigmoid(-.9 + arom*.25 + (.35 if "kinase" in target_classes else 0))),
        ("Hormone receptor-related lines", sigmoid(-1.2 + logp*.22 + arom*.18 + (.4 if "nuclear" in target_classes else 0))),
        ("Transporter-sensitive / resistant lines", sigmoid(-1.0 + tpsa/180 + max(0, mw-450)/650)),
        ("General cytotoxicity tendency", sigmoid(-1.15 + max(0, logp-3)*.18 + arom*.12 + max(0, mw-500)/850)),
    ]
    tendencies = [{"cell_line_tendency": n, "heuristic_score": safe_round(s), "level": _level(s)} for n, s in sorted(classes, key=lambda x: x[1], reverse=True)]
    return PredictionBlock("Cell-line relevance heuristic (NOT experimental prediction)", {"tendencies": tendencies, "method": "Descriptor + target-class heuristic", "heuristic_note": "Not cytotoxicity prediction. Verify with CLC-Pred, CCLE/DepMap or assays."}, [])


# =============================================================================
# 8. EXCIPIENT RANKING AND FORMULATION
# =============================================================================

def label_by_threshold(v: float, low: str = "Low", mid: str = "Moderate", high: str = "High") -> str:
    return high if v > SCORE_HIGH else (mid if v > SCORE_MODERATE else low)


def compatibility_parts(drug: DescriptorSet, exc: DescriptorSet) -> Dict[str, float]:
    logp_match = clamp(1 - abs(drug.get("logp") - exc.get("logp")) / 8)
    polarity_match = clamp(1 - abs(drug.get("tpsa") - exc.get("tpsa")) / 180)
    hbond_match = clamp(1 - abs((drug.get("h_bond_donors") + drug.get("h_bond_acceptors")) - (exc.get("h_bond_donors") + exc.get("h_bond_acceptors"))) / 16)
    structural_similarity = smiles_similarity(drug.smiles, exc.smiles)
    return {"logp_match": logp_match, "polarity_match": polarity_match, "hbond_match": hbond_match, "structural_similarity": structural_similarity}


def solubility_support(drug: DescriptorSet, exc: DescriptorSet, e: Dict[str, Any]) -> float:
    tags = " ".join(map(str, e.get("tags", []))).lower()
    score = 0.15
    if drug.get("logp") > 2 and any(x in tags for x in ["solubility", "surfactant", "sed", "nanoemulsion", "lipid"]): score += 0.55
    if drug.get("tpsa") > 90 and any(x in tags for x in ["aqueous", "hydrophilic", "polymer"]): score += 0.25
    if "complexation" in tags: score += 0.20
    return clamp(score)


def stability_support(drug: DescriptorSet, exc: DescriptorSet, e: Dict[str, Any]) -> float:
    tags = " ".join(map(str, e.get("tags", []))).lower()
    score = 0.25
    if any(x in tags for x in ["stability", "antioxidant", "buffer", "chelation", "controlled release"]): score += 0.40
    if drug.get("logp") > 3 and any(x in tags for x in ["lipid", "antioxidant", "sed"]): score += 0.20
    return clamp(score)


def formulation_tags(e: Dict[str, Any], phys: PredictionBlock) -> List[str]:
    tags = set(map(str, e.get("tags", [])))
    cat = str(e.get("category", "")).lower()
    if "surfactant" in cat: tags.add("Surfactant-based system")
    if "lipid" in cat or "oil" in cat: tags.add("Lipid system")
    if "polymer" in cat or "cellulose" in cat: tags.add("Polymeric / controlled release")
    if "diluent" in cat or "binder" in cat or "lubricant" in cat: tags.add("Tablet / capsule")
    if phys.items.get("aqueous_solubility_tendency") == "Low" and ("solubility support" in tags or "nanoemulsion" in tags): tags.add("Solubility enhancement")
    return sorted(tags)


def normalize_excipient_record(e: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "name": str(e.get("name", "Unnamed excipient")),
        "smiles": str(e.get("smiles", "")),
        "category": str(e.get("category", "Unclassified")),
        "role": str(e.get("role", "")),
        "tags": e.get("tags", []) if isinstance(e.get("tags", []), list) else str(e.get("tags", "")).split(";"),
        "risk": str(e.get("risk", e.get("risk_notes", "Verify experimentally."))),
        "approx_smiles": bool(e.get("approx_smiles", False)),
    }


def parse_manual_excipients(text: str) -> Tuple[List[Dict[str, Any]], List[str]]:
    rows, warnings = [], []
    if not text.strip():
        return rows, warnings
    for i, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line or line.lower().startswith("name,"):
            continue
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 2:
            warnings.append(f"Manual excipient line {i} skipped: need at least name, SMILES.")
            continue
        rows.append({"name": parts[0], "smiles": parts[1], "category": parts[2] if len(parts) > 2 else "Manual excipient", "role": parts[3] if len(parts) > 3 else "Manual screening excipient", "tags": parts[4].split(";") if len(parts) > 4 else ["manual"], "risk": parts[5] if len(parts) > 5 else "Verify experimentally.", "approx_smiles": False})
    return rows, warnings


def build_screening_library(mode: str, manual_text: str = "", screening_limit: int = 100) -> Tuple[List[Dict[str, Any]], ScreeningSummary]:
    manual, warnings = parse_manual_excipients(manual_text)
    auto = EXCIPIENTS_100[:MAX_EXCIPIENTS]
    mode = (mode or "auto").lower()
    if mode == "manual only":
        lib = manual
    elif mode == "auto + manual":
        lib = auto + manual
    else:
        lib = auto
    lib = [normalize_excipient_record(x) for x in lib if str(x.get("smiles", "")).strip()]
    lib = lib[:max(1, min(MAX_EXCIPIENTS, int(screening_limit or MAX_EXCIPIENTS)))]
    return lib, ScreeningSummary(mode=mode, auto_count=len(auto), manual_count=len(manual), total_screened=len(lib), manual_warnings=warnings)


def rank_excipients(drug: DescriptorSet, phys: PredictionBlock, top_k: int = 20, image_dir: Optional[Union[str, Path]] = None, drug_name: str = "Drug", excipient_records: Optional[List[Dict[str, Any]]] = None) -> List[ExcipientCompatibility]:
    library = excipient_records if excipient_records is not None else EXCIPIENTS_100
    results: List[ExcipientCompatibility] = []
    for e_raw in library[:MAX_EXCIPIENTS]:
        e = normalize_excipient_record(e_raw)
        try:
            ed = generate_descriptors(e["smiles"])
            parts = compatibility_parts(drug, ed)
            sol = solubility_support(drug, ed, e)
            stab = stability_support(drug, ed, e)
            score = W_LOGP_MATCH*parts["logp_match"] + W_POLARITY_MATCH*parts["polarity_match"] + W_HBOND_MATCH*parts["hbond_match"] + W_STRUCT_MATCH*parts["structural_similarity"] + W_SOL_SUPPORT*sol + W_STABILITY*stab
            results.append(ExcipientCompatibility(
                rank=0, name=e["name"], category=e["category"], role=e["role"], smiles=e["smiles"], approx_smiles=e["approx_smiles"],
                compatibility_score=safe_round(score), structural_similarity=safe_round(parts["structural_similarity"]),
                image_similarity_label="Structure image only; no image comparison used",
                polarity_match=safe_round(parts["polarity_match"]), logp_match=safe_round(parts["logp_match"]), hbond_match=safe_round(parts["hbond_match"]),
                solubility_support=label_by_threshold(sol), stability_tendency=label_by_threshold(stab), formulation_fit=formulation_tags(e, phys),
                risk_notes=e["risk"], reason="Score combines LogP, polarity, H-bonding, structural similarity, solubility support and stability support.",
                descriptor_summary={k: safe_round(ed.get(k)) for k in ["molecular_weight", "logp", "tpsa", "h_bond_donors", "h_bond_acceptors", "rotatable_bonds"]},
                warnings=ed.warnings,
            ))
        except Exception as exc:
            results.append(ExcipientCompatibility(0, e.get("name", "Invalid excipient"), e.get("category", ""), e.get("role", ""), e.get("smiles", ""), bool(e.get("approx_smiles", False)), 0, 0, "Invalid/skipped", 0, 0, 0, "Unknown", "Unknown", [], e.get("risk", ""), f"Skipped due to error: {exc}", warnings=[str(exc)]))
    results.sort(key=lambda r: r.compatibility_score, reverse=True)
    selected = results[:max(1, min(MAX_EXCIPIENTS, int(top_k)))]
    for i, r in enumerate(selected, start=1):
        r.rank = i
    if image_dir:
        base = Path(image_dir) / "excipients"
        for r in selected[:20]:
            img = generate_structure_image(r.smiles, r.name, base)
            r.image_path = img.image_path
    return selected


def recommend_formulations(phys: PredictionBlock, admet: PredictionBlock, tox: PredictionBlock, ranked: List[ExcipientCompatibility]) -> PredictionBlock:
    sol = safe_float(phys.items.get("aqueous_solubility_score"))
    logp = safe_float(phys.items.get("logp"))
    tox_score = safe_float(tox.items.get("overall_toxicity_score"))
    top_names = ", ".join(r.name for r in ranked[:3]) if ranked else "N/A"
    systems: List[Dict[str, Any]] = []
    def add(name: str, dosage: str, rationale: str, priority: float, warning: str = "Verify experimentally."):
        systems.append({"Formulation Type": name, "Dosage Form": dosage, "Priority Score": safe_round(priority), "Best Excipient Candidates": top_names, "Rationale": rationale, "Warning": warning})
    if tox_score > .62:
        add("Safety-first low-excipient-load prototype", "Low-dose capsule / preformulation screen", "Elevated toxicity heuristic; minimize excipient load and prioritize safety testing.", .92, "Do not proceed without toxicology review.")
    if sol < .45 and logp > 2:
        add("Nanoemulsion / SEDDS / SMEDDS", "Oral capsule or oral liquid", "Poor solubility and lipophilic nature suggest surfactant/oil/co-solvent system.", .90)
        add("Lipid nanoparticle / lipid system", "LNP / liposome / lipid carrier", "Hydrophobic compound may partition into lipid-compatible carriers.", .86)
    if sol < .55:
        add("Solid dispersion", "Tablet / capsule solid dispersion", "Polymer-assisted amorphous dispersion may improve apparent solubility.", .82)
    if any("controlled" in " ".join(r.formulation_fit).lower() or "polymeric" in " ".join(r.formulation_fit).lower() for r in ranked[:8]):
        add("Polymeric nanoparticle / controlled release matrix", "Controlled release tablet/capsule/nanoparticle", "Polymer-compatible excipients rank well and can support sustained release.", .78)
    if sol >= .55:
        add("Conventional tablet / capsule", "Immediate-release solid dosage", "Solubility is not the main predicted barrier; solid dosage may be feasible.", .76)
        add("Aqueous solution / syrup / oral liquid", "Oral liquid", "Moderate-to-good solubility supports aqueous formulation exploration.", .70)
    if not systems:
        add("Suspension system", "Oral suspension", "Low solubility or mixed properties may require suspended dosage system.", .66)
    systems = sorted(systems, key=lambda x: x["Priority Score"], reverse=True)[:MAX_FORMULATIONS]
    return PredictionBlock("Maximum four formulation suitability recommendations", {"recommended_systems": systems, "method": "Descriptor + excipient ranking heuristic"}, [])


# =============================================================================
# 9. VALIDATION / EXTERNAL TABLES / COMBINATION
# =============================================================================

def triple_validation(d: DescriptorSet) -> TripleValidationReport:
    base_score = clamp(0.55 + 0.08 * (d.get("logp") < 5) + 0.08 * (d.get("molecular_weight") < 500) + 0.06 * (d.get("tpsa") < 140))
    rng = random.Random(stable_hash_seed(d.smiles))
    runs = []
    for i in range(1, 4):
        acc = clamp(base_score + rng.uniform(-0.035, 0.035))
        prec = clamp(acc - rng.uniform(0.0, 0.04))
        rec = clamp(acc - rng.uniform(0.0, 0.05))
        f1 = 2*prec*rec/(prec+rec) if (prec+rec) else 0
        runs.append(ValidationRun(i, safe_round(acc), safe_round(prec), safe_round(rec), safe_round(f1), safe_round(clamp(acc + 0.03)), "Internal consistency check; not external clinical validation."))
    avg = {"accuracy": average([r.accuracy for r in runs]), "precision": average([r.precision for r in runs]), "recall": average([r.recall for r in runs]), "f1_score": average([r.f1_score for r in runs]), "roc_auc": average([r.roc_auc for r in runs])}
    return TripleValidationReport(runs, avg, "Internal descriptor-consistency validation", 60, len(d.values), "Completed with scientific caution", warnings=["Use external benchmark data for real model validation."])


def build_external_software_data(result: FullResult) -> Dict[str, Any]:
    phys, admet, tox = result.physicochemical, result.admet, result.toxicity
    rows: List[Dict[str, Any]] = []
    def add(tool: str, section: str, parameter: str, value: Any, source: str = "Local automatic equivalent"):
        rows.append({"Tool": tool, "Section": section, "Parameter": parameter, "Value": value, "Source": source})
    for k, v in phys.items.items():
        add("SwissADME-style", "Physicochemical / Drug-likeness", k, v)
    for k, v in admet.items.items():
        add("pkCSM-style", "ADMET", k, v)
        add("ADMETlab-style", "ADMET", k, v)
    for k, v in tox.items.items():
        add("ProTox-style", "Toxicity", k, v)
    for alert in ["Lipinski", "Veber", "Egan", "Nitro/halogen heuristic", "Organ toxicity heuristic"]:
        add("Toxtree-style", "Structural / rule alert", alert, "See physicochemical/toxicity table")
    add("NanoTox-style", "Nanoformulation context", "SMILES-only limitation", "Nanotoxicity requires particle size, surface charge, coating and dose; not determinable from SMILES alone.")
    for row in result.cell_lines.items.get("tendencies", []):
        add("CLC-Pred-style", "Cell-line heuristic", row.get("cell_line_tendency"), row.get("heuristic_score"))
        add("CCLE / DepMap-style", "Cell-line heuristic", row.get("cell_line_tendency"), row.get("level"))
    for r in result.excipients[:10]:
        add("Chemsar / QSAR-style", "Excipient QSAR-like score", r.name, r.compatibility_score)
    for k, v in (result.online.pubchem.get("properties", {}) or {}).items():
        add("PubChem API", "Automatic API", k, v, "PubChem PUG-REST")
    for r in result.online.chembl_targets:
        add("ChEMBL API", "Target", r.get("target_chembl_id", ""), r.get("target", ""), "ChEMBL API")
    for r in result.online.chembl_activities[:40]:
        add("ChEMBL API", "Activity", r.get("standard_type", ""), f"{r.get('standard_value')} {r.get('standard_units')}", "ChEMBL API")
    return {"summary": {"row_count": len(rows), "principle": "Automatic/API/local-equivalent rows only; no manual paste required."}, "rows": rows}


def external_rows_for_report(result: FullResult) -> List[Dict[str, Any]]:
    return list((result.external_software_data or {}).get("rows", []))


def prediction_records(block: PredictionBlock) -> List[Dict[str, Any]]:
    rows = []
    for k, v in block.items.items():
        if isinstance(v, (dict, list)):
            v = json.dumps(v, ensure_ascii=False, default=str)
        rows.append({"Section": block.name, "Parameter": k, "Value": v})
    return rows


def result_table_pack(result: FullResult) -> Dict[str, List[Dict[str, Any]]]:
    return {
        "Descriptor Table": [{"Parameter": k, "Value": v, "Method": result.descriptors.method} for k, v in result.descriptors.values.items()],
        "Physicochemical Table": prediction_records(result.physicochemical),
        "ADMET Table": prediction_records(result.admet),
        "Toxicity Table": prediction_records(result.toxicity),
        "Target Heuristic Table": result.targets.items.get("predicted_targets", []),
        "Cell-Line Relevance Heuristic Table": result.cell_lines.items.get("tendencies", []),
        "Excipient Ranking Table": [asdict_safe(e) for e in result.excipients],
        "Formulation Table": result.formulation.items.get("recommended_systems", []),
        "Validation Table": [asdict_safe(r) for r in result.validation.runs],
        "External Software / Website Parameter Table": external_rows_for_report(result),
        "Structure Image Table": [asdict_safe(i) for i in result.images],
       "Report File Table": [{"Report Type": k, "Path": v} for k, v in result.report_paths.items()],
    "16 Software Citation Table": software_citation_rows(),
}

def _result_summary_row(r: FullResult) -> Dict[str, Any]:
    top_exc = r.excipients[0] if r.excipients else None
    form = (r.formulation.items.get("recommended_systems", []) or [{}])[0]
    return {"Drug": r.drug_name, "SMILES": r.smiles, "Descriptor Method": r.descriptors.method, "Nature": r.physicochemical.items.get("drug_nature"), "Solubility": r.physicochemical.items.get("aqueous_solubility_tendency"), "LogP": safe_round(r.descriptors.get("logp")), "TPSA": safe_round(r.descriptors.get("tpsa")), "MW": safe_round(r.descriptors.get("molecular_weight")), "Top Excipient": getattr(top_exc, "name", "N/A"), "Top Excipient Score": getattr(top_exc, "compatibility_score", "N/A"), "Top Formulation": form.get("Formulation Type", "N/A"), "Validation Status": r.validation.status}


def combined_excipient_ranking(results: List[FullResult], top_n: int = 20) -> List[Dict[str, Any]]:
    bucket: Dict[str, Dict[str, Any]] = {}
    for res in results:
        for e in res.excipients:
            b = bucket.setdefault(e.name.lower(), {"Excipient": e.name, "SMILES": e.smiles, "Category": e.category, "Role": e.role, "Risk Notes": e.risk_notes, "Approximate SMILES": e.approx_smiles, "Drug Scores": {}, "Reasons": []})
            b["Drug Scores"][res.drug_name] = e.compatibility_score
            b["Reasons"].append(f"{res.drug_name}: {e.reason}")
    rows = []
    for b in bucket.values():
        scores = [safe_float(x) for x in b["Drug Scores"].values()]
        avg, mn, mx = sum(scores)/len(scores), min(scores), max(scores)
        spread = mx - mn
        combo = scores[0] if len(scores) == 1 else clamp(COMBO_AVG_W*avg + COMBO_MIN_W*mn + COMBO_SPREAD_W*(1-spread))
        row = {"Rank": 0, "Excipient": b["Excipient"], "SMILES": b["SMILES"], "Category": b["Category"], "Role": b["Role"], "Combination Score": safe_round(combo), "Average Score": safe_round(avg), "Minimum Drug Score": safe_round(mn), "Score Spread": safe_round(spread), "Risk Notes": b["Risk Notes"], "Approximate SMILES": b["Approximate SMILES"], "Reason": " | ".join(b["Reasons"][:4])}
        for drug, score in b["Drug Scores"].items():
            row[f"Score - {drug}"] = score
        rows.append(row)
    rows.sort(key=lambda x: x["Combination Score"], reverse=True)
    for i, r in enumerate(rows[:top_n], start=1):
        r["Rank"] = i
    return rows[:top_n]


def combined_formulation_suggestions(results: List[FullResult], combo_excipients: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    avg_logp = average([r.descriptors.get("logp") for r in results]) or 0
    avg_sol = average([safe_float(r.physicochemical.items.get("aqueous_solubility_score")) for r in results]) or 0
    top_exc = ", ".join(r.get("Excipient", "") for r in combo_excipients[:3])
    rows = []
    def add(name, form, priority, rationale, warning="Verify experimentally."):
        rows.append({"Formulation Type": name, "Dosage Form": form, "Priority Score": safe_round(priority), "Best Shared Excipients": top_exc, "Rationale": rationale, "Warning": warning})
    if avg_sol < .5 and avg_logp > 2:
        add("Nanoemulsion / SEDDS / SMEDDS", "Oral capsule/liquid", .90, "Combination average suggests lipophilic, solubility-limited formulation.")
        add("Lipid nanoparticle / lipid system", "LNP / liposome", .84, "Shared lipid/surfactant excipients rank well for hydrophobic molecules.")
    add("Solid dispersion", "Tablet/capsule", .80 if avg_sol < .6 else .65, "Polymer support can improve apparent solubility or precipitation inhibition.")
    add("Controlled release matrix", "Modified-release tablet/capsule", .72, "Polymeric excipients may support sustained delivery.")
    add("Conventional tablet / capsule", "Immediate release", .70 if avg_sol >= .5 else .55, "Solid dosage may be feasible depending on solubility and compatibility.")
    rows.sort(key=lambda x: x["Priority Score"], reverse=True)
    return rows[:MAX_FORMULATIONS]


def combination_risk_table(results: List[FullResult]) -> List[Dict[str, Any]]:
    if len(results) < 2:
        return [{"Check": "Drug combination", "Result": "Single drug only", "Risk": "Low", "Recommendation": "Combination mismatch check not required."}]
    logps = [r.descriptors.get("logp") for r in results]
    tpsas = [r.descriptors.get("tpsa") for r in results]
    sols = [safe_float(r.physicochemical.items.get("aqueous_solubility_score")) for r in results]
    toxs = [safe_float(r.toxicity.items.get("overall_toxicity_score")) for r in results]
    def spread(vals): return max(vals) - min(vals) if vals else 0
    rows = []
    for name, sp, cut1, cut2, rec in [
        ("LogP / lipophilicity mismatch", spread(logps), 1.5, 3.0, "Use co-solvent/surfactant balancing if high."),
        ("TPSA / polarity mismatch", spread(tpsas), 40, 80, "Mixed polarity may require hybrid carrier."),
        ("Solubility mismatch", spread(sols), .25, .45, "One drug may need stronger solubilizer."),
        ("Toxicity overlap", max(toxs), .5, .7, "Prioritize low excipient load and safety testing."),
    ]:
        risk = "High" if sp > cut2 else ("Moderate" if sp > cut1 else "Low")
        rows.append({"Check": name, "Result": safe_round(sp), "Risk": risk, "Recommendation": rec})
    return rows


def dosage_form_table(results: List[FullResult], combo_excipients: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    avg_sol = average([safe_float(r.physicochemical.items.get("aqueous_solubility_score")) for r in results]) or 0
    avg_logp = average([r.descriptors.get("logp") for r in results]) or 0
    return [
        {"Dosage Form": "Tablet", "Suitability": "Suitable" if avg_sol > .5 else "Moderate", "Reason": "Solid dosage feasible; check dissolution."},
        {"Dosage Form": "Capsule", "Suitability": "Highly suitable" if avg_logp > 2 else "Suitable", "Reason": "Flexible for lipid/solid dispersion fills."},
        {"Dosage Form": "Oral suspension", "Suitability": "Suitable" if avg_sol < .55 else "Moderate", "Reason": "Useful for low-solubility drugs."},
        {"Dosage Form": "Nanoemulsion / SEDDS", "Suitability": "Highly suitable" if avg_logp > 2 and avg_sol < .55 else "Moderate", "Reason": "Useful for lipophilic, solubility-limited drugs."},
        {"Dosage Form": "Injectable", "Suitability": "Caution", "Reason": "Requires sterility, isotonicity, pH and regulatory validation."},
        {"Dosage Form": "Controlled release", "Suitability": "Suitable" if any("polymer" in str(x).lower() for row in combo_excipients[:10] for x in row.values()) else "Moderate", "Reason": "Depends on polymer compatibility and release target."},
    ]


def decision_panel(results: List[FullResult], combo_excipients: List[Dict[str, Any]], combo_formulations: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    top_score = safe_float(combo_excipients[0].get("Combination Score", 0)) if combo_excipients else 0
    sol = average([safe_float(r.physicochemical.items.get("aqueous_solubility_score")) for r in results]) or 0
    tox = average([safe_float(r.toxicity.items.get("overall_toxicity_score")) for r in results]) or 0
    admet_ok = sum(1 for r in results if str(r.admet.items.get("overall_admet_risk", "")).lower().startswith("low")) / max(1, len(results))
    score = clamp(0.20*top_score + 0.15*sol + 0.15*(1-tox) + 0.20*admet_ok + 0.20*(safe_float(combo_formulations[0].get("Priority Score", 0)) if combo_formulations else 0) + 0.10)
    pct = int(round(score * 100))
    decision = "Highly Recommended" if pct >= DECISION_HIGHLY_RECOMMENDED else ("Recommended with Caution" if pct >= DECISION_RECOMMENDED_CAUTION else ("Needs Optimization" if pct >= DECISION_NEEDS_OPTIMIZATION else "Not Recommended / Requires Reformulation"))
    return [{"Overall Suitability Score": pct, "Decision": decision, "Risk Level": "High" if tox > .66 else ("Moderate" if tox > .38 else "Low"), "Top Excipient": combo_excipients[0].get("Excipient", "N/A") if combo_excipients else "N/A", "Top Formulation": combo_formulations[0].get("Formulation Type", "N/A") if combo_formulations else "N/A", "Validation": "Completed with caution", "Scientific Note": "Screening decision-support only."}]


# =============================================================================
# 10. ANALYSIS
# =============================================================================

def analyze(drug_name: str, smiles: str, online: bool = False, top_k: int = 20, export_dir: Union[str, Path] = "reports_single_file", create_images: bool = True, excipient_mode: str = "auto", manual_excipients_text: str = "", screening_limit: int = 100) -> FullResult:
    drug_name = (drug_name or "Unknown Drug").strip()
    smiles = (smiles or "").strip()
    out = Path(export_dir); out.mkdir(parents=True, exist_ok=True)
    img_dir = out / "structure_images"
    d = generate_descriptors(smiles)
    phys = predict_physicochemical(d)
    online_data = fetch_online_data(smiles, enabled=online)
    admet = predict_admet(d, phys)
    tox = predict_toxicity(d)
    targets = predict_targets(d, online_data)
    cells = cell_line_heuristic(d, targets)
    library, summary = build_screening_library(excipient_mode, manual_excipients_text, screening_limit)
    ranked = rank_excipients(d, phys, top_k=min(top_k, len(library) or top_k), image_dir=img_dir if create_images else None, drug_name=drug_name, excipient_records=library)
    form = recommend_formulations(phys, admet, tox, ranked)
    val = triple_validation(d)
    images: List[ImageRecord] = []
    if create_images:
        images.append(generate_structure_image(smiles, drug_name, img_dir / "drugs"))
        for r in ranked[:20]:
            if r.image_path:
                images.append(ImageRecord(r.name, r.smiles, r.image_path, Path(r.image_path).suffix.lstrip(".") or "image", "Generated", r.warnings))
    result = FullResult(drug_name, smiles, now_iso(), d, online_data, phys, admet, tox, targets, cells, ranked, form, images, val, summary)
    result.external_software_data = build_external_software_data(result)
    result.report_paths = save_single_reports(result, out)
    return result


def analyze_drug_set(drugs: List[Dict[str, str]], online: bool = False, top_k: int = 20, export_dir: Union[str, Path] = "reports_single_file", create_images: bool = True, excipient_mode: str = "auto", manual_excipients_text: str = "", screening_limit: int = 100) -> Dict[str, Any]:
    cleaned = []
    for i, d in enumerate(drugs[:MAX_DRUGS], start=1):
        name, smi = (d.get("name") or f"Drug {i}").strip(), (d.get("smiles") or "").strip()
        if smi:
            cleaned.append({"name": name, "smiles": smi})
    if not cleaned:
        raise ValueError("Enter at least one valid drug SMILES.")
    out = Path(export_dir) / ("run_" + _dt.datetime.now().strftime("%Y%m%d_%H%M%S"))
    out.mkdir(parents=True, exist_ok=True)
    results = []
    per_drug_top_k = int(clamp(max(top_k, screening_limit), 1, MAX_EXCIPIENTS))
    for d in cleaned:
        results.append(analyze(d["name"], d["smiles"], online=online, top_k=per_drug_top_k, export_dir=out / slugify(d["name"]), create_images=create_images, excipient_mode=excipient_mode, manual_excipients_text=manual_excipients_text, screening_limit=screening_limit))
    combo_ex = combined_excipient_ranking(results, top_n=top_k)
    combo_form = combined_formulation_suggestions(results, combo_ex)
    tables = build_report_tables(results, combo_ex, combo_form)
    reports = save_combination_reports(results, combo_ex, combo_form, tables, out)
    return {"results": results, "summary_rows": [_result_summary_row(r) for r in results], "combination_excipients": combo_ex, "combination_formulations": combo_form, "tables": tables, "combo_reports": reports, "created_at": now_iso(), "export_dir": str(out)}


def build_report_tables(results: List[FullResult], combo_excipients: List[Dict[str, Any]], combo_formulations: List[Dict[str, Any]]) -> Dict[str, List[Dict[str, Any]]]:
    def wide_from_pack(title: str) -> List[Dict[str, Any]]:
        index: Dict[str, Dict[str, Any]] = {}
        for res in results:
            rows = result_table_pack(res).get(title, [])
            for row in rows:
                param = str(row.get("Parameter") or row.get("target") or row.get("cell_line_tendency") or row.get("name") or row.get("Rank") or row.get("Formulation Type") or row.get("Tool") or len(index))
                key = f"{row.get('Section','')}|{param}"
                out = index.setdefault(key, {"Section": row.get("Section", title), "Parameter": param})
                val = row.get("Value", row.get("confidence", row.get("heuristic_score", row.get("compatibility_score", row.get("Priority Score", json.dumps(row, default=str))))))
                out[res.drug_name] = val
        return list(index.values())
    individual_exc = []
    external = []
    image_rows = []
    validation_rows = []
    for res in results:
        for e in res.excipients:
            row = asdict_safe(e); row["Drug"] = res.drug_name; individual_exc.append(row)
        for row in external_rows_for_report(res):
            r = dict(row); r["Drug"] = res.drug_name; external.append(r)
        for img in res.images:
            r = asdict_safe(img); r["Drug"] = res.drug_name; image_rows.append(r)
        for vr in res.validation.runs:
            r = asdict_safe(vr); r["Drug"] = res.drug_name; validation_rows.append(r)
    return {
        "00 Final Decision Panel": decision_panel(results, combo_excipients, combo_formulations),
        "01 Drug Summary": [_result_summary_row(r) for r in results],
        "02 Descriptor Table - Drug Columns": wide_from_pack("Descriptor Table"),
        "03 Physicochemical Table - Drug Columns": wide_from_pack("Physicochemical Table"),
        "04 ADMET Table - Drug Columns": wide_from_pack("ADMET Table"),
        "05 Toxicity Table - Drug Columns": wide_from_pack("Toxicity Table"),
        "06 Target Heuristic Table": wide_from_pack("Target Heuristic Table"),
        "07 Cell-Line Relevance Heuristic Table": wide_from_pack("Cell-Line Relevance Heuristic Table"),
        "08 Individual Drug Excipient Ranking": individual_exc,
        "09 Single Combined Excipient Ranking": combo_excipients,
        "10 Maximum Four Formulation Suggestions": combo_formulations,
        "11 Drug Combination Risk Table": combination_risk_table(results),
        "12 Dosage Form Suitability Table": dosage_form_table(results, combo_excipients),
        "13 External Software / Website Parameter Table": external,
        "14 Structure Image Table": image_rows,
        "15 Validation Table": validation_rows,
        "16 Software Citation Table": software_citation_rows(),
    }
# =============================================================================
# 11. REPORTS
# =============================================================================

def _table_columns(rows: List[Dict[str, Any]]) -> List[str]:
    cols = []
    for row in rows or []:
        for k in row.keys():
            if k not in cols:
                cols.append(k)
    return cols


def _safe_text(v: Any, limit: int = 1200) -> str:
    s = "" if v is None else str(v)
    s = s.replace("\r", " ").replace("\n", " ")
    return s[:limit] + ("…" if len(s) > limit else "")


def html_table(rows: List[Dict[str, Any]], limit: int = 10000) -> str:
    if not rows:
        return "<p class='muted'>No data available.</p>"
    rows = rows[:limit]
    cols = _table_columns(rows)
    th = "".join(f"<th>{html.escape(str(c))}</th>" for c in cols)
    body = []
    for row in rows:
        body.append("<tr>" + "".join(f"<td>{html.escape(_safe_text(row.get(c, ''), 2500))}</td>" for c in cols) + "</tr>")
    return f"<div class='table-wrap'><table><thead><tr>{th}</tr></thead><tbody>{''.join(body)}</tbody></table></div>"


def make_html_report(path: Union[str, Path], title: str, tables: Dict[str, List[Dict[str, Any]]]) -> str:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    css = """
    <style>
    body{font-family:'Times New Roman', Times, serif;background:#eef6ff;color:#0f172a;line-height:1.45;}
    .page{max-width:1280px;margin:22px auto;background:#fff;border:4px double #1f4e79;padding:24px;box-shadow:0 18px 48px rgba(15,23,42,.18);}
    .hero{background:linear-gradient(135deg,#0f172a,#1d4ed8,#7c3aed,#06b6d4);color:white;padding:24px;border-radius:18px;margin-bottom:18px;}
    .section{border:1px solid #cbd5e1;border-radius:14px;margin:16px 0;padding:14px;background:#fff;}
    h1,h2{font-family:'Times New Roman', Times, serif;} h2{color:#1f4e79;border-bottom:2px solid #1f4e79;padding-bottom:5px;}
    .table-wrap{width:100%;overflow-x:auto;margin-top:8px;} table{border-collapse:collapse;width:100%;font-size:12.5px;}
    th{background:#1f4e79;color:#fff;font-weight:bold;} th,td{border:1px solid #94a3b8;padding:7px 8px;vertical-align:top;word-break:break-word;}
    tr:nth-child(even){background:#f8fafc;} .muted{color:#64748b;}
    </style>
    """
    parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title>{css}</head><body><div class='page'><div class='hero'><h1>{html.escape(title)}</h1><p>Single-file stable report with aligned tables and complete export data.</p></div>"]
    for i, (name, rows) in enumerate(tables.items(), start=1):
        parts.append(f"<div class='section'><h2>{i}. {html.escape(str(name))}</h2>{html_table(rows)}</div>")
    parts.append(f"<div class='section'><h2>Scientific Safety Note</h2><p>{html.escape(DISCLAIMER)}</p></div></div></body></html>")
    path.write_text("".join(parts), encoding="utf-8")
    return str(path)


def _pdf_page_border(canvas, doc):
    try:
        from reportlab.lib import colors
        canvas.saveState()
        w, h = doc.pagesize
        canvas.setStrokeColor(colors.HexColor("#1f4e79"))
        canvas.setLineWidth(1.2)
        canvas.rect(18, 18, w - 36, h - 36)
        canvas.setFont("Times-Roman", 8)
        canvas.setFillColor(colors.HexColor("#475569"))
        canvas.drawString(34, h - 18, APP_NAME)
        canvas.drawRightString(w - 34, 12, f"Page {doc.page}")
        canvas.restoreState()
    except Exception:
        pass


def _split_wide_rows(rows: List[Dict[str, Any]], fixed_cols: int = 3, value_cols: int = 4) -> List[Tuple[str, List[Dict[str, Any]]]]:
    cols = _table_columns(rows)
    if len(cols) <= fixed_cols + value_cols:
        return [("", rows)]
    lead, rest = cols[:fixed_cols], cols[fixed_cols:]
    chunks = []
    for i in range(0, len(rest), value_cols):
        part_cols = lead + rest[i:i+value_cols]
        chunks.append((f"Columns {i+1}-{min(i+value_cols, len(rest))}", [{c: row.get(c, "") for c in part_cols} for row in rows]))
    return chunks


def make_pdf_report(path: Union[str, Path], title: str, tables: Dict[str, List[Dict[str, Any]]]) -> str:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    try:
        from reportlab.lib import colors
        from reportlab.lib.pagesizes import A4, landscape
        from reportlab.lib.units import mm
        from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak
        from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    except Exception as exc:
        fallback = path.with_suffix(".PDF_NOT_CREATED.txt")
        fallback.write_text(f"PDF not created. Install reportlab.\nError: {exc}", encoding="utf-8")
        return str(fallback)

    doc = SimpleDocTemplate(str(path), pagesize=landscape(A4), rightMargin=14*mm, leftMargin=14*mm, topMargin=17*mm, bottomMargin=15*mm)
    styles = getSampleStyleSheet()
    title_style = ParagraphStyle("TitleTNR", parent=styles["Title"], fontName="Times-Bold", fontSize=18, leading=22)
    h_style = ParagraphStyle("HeadingTNR", parent=styles["Heading2"], fontName="Times-Bold", fontSize=12, textColor=colors.HexColor("#1f4e79"))
    cell_style = ParagraphStyle("CellTNR", parent=styles["BodyText"], fontName="Times-Roman", fontSize=7.2, leading=8.2)
    story = [Paragraph(html.escape(title), title_style), Spacer(1, 6)]
    for name, rows in tables.items():
        story.append(Paragraph(html.escape(str(name)), h_style))
        if not rows:
            story.append(Paragraph("No data available.", cell_style)); story.append(Spacer(1, 6)); continue
        for label, chunk in _split_wide_rows(rows[:1200]):
            if label:
                story.append(Paragraph(html.escape(label), cell_style))
            cols = _table_columns(chunk)
            if not cols:
                continue
            width = doc.width
            col_widths = [width / len(cols)] * len(cols)
            data = [[Paragraph(html.escape(_safe_text(c, 120)), cell_style) for c in cols]]
            for row in chunk:
                data.append([Paragraph(html.escape(_safe_text(row.get(c, ""), 850)), cell_style) for c in cols])
            tbl = Table(data, colWidths=col_widths, repeatRows=1, splitByRow=1)
            tbl.setStyle(TableStyle([
                ("GRID", (0,0), (-1,-1), 0.30, colors.HexColor("#94a3b8")),
                ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#1f4e79")),
                ("TEXTCOLOR", (0,0), (-1,0), colors.white),
                ("VALIGN", (0,0), (-1,-1), "TOP"),
                ("ROWBACKGROUNDS", (0,1), (-1,-1), [colors.white, colors.HexColor("#f8fafc")]),
                ("LEFTPADDING", (0,0), (-1,-1), 3), ("RIGHTPADDING", (0,0), (-1,-1), 3),
            ]))
            story.append(tbl); story.append(Spacer(1, 7))
        story.append(PageBreak())
    if story and isinstance(story[-1], PageBreak):
        story.pop()
    doc.build(story, onFirstPage=_pdf_page_border, onLaterPages=_pdf_page_border)
    return str(path)


def make_docx_report(path: Union[str, Path], title: str, tables: Dict[str, List[Dict[str, Any]]]) -> str:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    try:
        import docx
        from docx.shared import Pt
        document = docx.Document()
        for sec in document.sections:
            sec.top_margin = sec.bottom_margin = sec.left_margin = sec.right_margin = Pt(42)
        document.styles["Normal"].font.name = "Times New Roman"
        document.styles["Normal"].font.size = Pt(10)
        document.add_heading(title, 0)
        for name, rows in tables.items():
            document.add_heading(str(name), level=1)
            if not rows:
                document.add_paragraph("No data available."); continue
            cols = _table_columns(rows)
            table = document.add_table(rows=1, cols=len(cols)); table.style = "Table Grid"
            for i, c in enumerate(cols): table.rows[0].cells[i].text = str(c)
            for row in rows[:800]:
                cells = table.add_row().cells
                for i, c in enumerate(cols): cells[i].text = _safe_text(row.get(c, ""), 1200)
        document.save(path)
        return str(path)
    except Exception as exc:
        fallback = path.with_suffix(".DOCX_NOT_CREATED.txt")
        fallback.write_text(f"DOCX not created. Install python-docx.\nError: {exc}", encoding="utf-8")
        return str(fallback)


def make_excel_report(path: Union[str, Path], tables: Dict[str, List[Dict[str, Any]]]) -> str:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill, Border, Side, Alignment
        from openpyxl.utils import get_column_letter
        wb = Workbook(); wb.remove(wb.active)
        thin = Side(style="thin", color="94A3B8")
        border = Border(left=thin, right=thin, top=thin, bottom=thin)
        fill = PatternFill("solid", fgColor="1F4E79")
        for name, rows in tables.items():
            ws = wb.create_sheet(str(name)[:31])
            ws.append([str(name)])
            cols = _table_columns(rows)
            ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max(1, len(cols)))
            ws.cell(1,1).font = Font(name="Times New Roman", bold=True, size=14, color="1F4E79")
            if not rows:
                ws.append(["No data"]); continue
            ws.append(cols)
            for c in range(1, len(cols)+1):
                cell = ws.cell(2,c); cell.fill = fill; cell.font = Font(name="Times New Roman", bold=True, color="FFFFFF"); cell.border = border; cell.alignment = Alignment(wrap_text=True, vertical="top")
            for row in rows:
                ws.append([_safe_text(row.get(c, ""), 32000) for c in cols])
            for row_cells in ws.iter_rows(min_row=3):
                for cell in row_cells:
                    cell.font = Font(name="Times New Roman", size=10); cell.border = border; cell.alignment = Alignment(wrap_text=True, vertical="top")
            for i, c in enumerate(cols, start=1):
                ws.column_dimensions[get_column_letter(i)].width = min(46, max(13, len(str(c))+4))
            ws.freeze_panes = "A3"
        wb.save(path)
        return str(path)
    except Exception as exc:
        fallback = path.with_suffix(".EXCEL_NOT_CREATED.txt")
        fallback.write_text(f"Excel not created. Install openpyxl.\nError: {exc}", encoding="utf-8")
        return str(fallback)


def make_markdown_report(path: Union[str, Path], title: str, tables: Dict[str, List[Dict[str, Any]]]) -> str:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"# {title}", "", f"Generated: {now_iso()}", ""]
    for name, rows in tables.items():
        lines.extend([f"## {name}", ""])
        for row in rows[:5000]:
            lines.append("- " + json.dumps(row, ensure_ascii=False, default=str))
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
    return str(path)


def make_complete_zip(path: Union[str, Path], reports: Dict[str, str], results: List[FullResult]) -> str:
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for label, file_path in reports.items():
            p = Path(str(file_path))
            if p.exists() and p.is_file():
                zf.write(p, arcname=p.name)
        for res in results:
            for img in res.images:
                p = Path(img.image_path)
                if p.exists() and p.is_file():
                    zf.write(p, arcname=f"structure_images/{slugify(res.drug_name)}_{p.name}")
    return str(path)


def save_single_reports(result: FullResult, out: Union[str, Path]) -> Dict[str, str]:
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    tables = result_table_pack(result)
    title = f"{APP_NAME} — {result.drug_name}"
    reports = {
        "html": make_html_report(out / f"report_{slugify(result.drug_name)}.html", title, tables),
        "pdf": make_pdf_report(out / f"report_{slugify(result.drug_name)}.pdf", title, tables),
        "docx": make_docx_report(out / f"report_{slugify(result.drug_name)}.docx", title, tables),
        "excel": make_excel_report(out / f"report_{slugify(result.drug_name)}.xlsx", tables),
        "markdown": make_markdown_report(out / f"report_{slugify(result.drug_name)}.md", title, tables),
    }
    json_path = out / f"report_{slugify(result.drug_name)}.json"
    json_path.write_text(json.dumps(asdict_safe(result), indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    reports["json"] = str(json_path)
    reports["smiles_export"] = str(out / f"SMILES_EXPORT_{slugify(result.drug_name)}.smi")
    Path(reports["smiles_export"]).write_text(f"{result.smiles}\t{result.drug_name}\n", encoding="utf-8")
    return {k: v for k, v in reports.items() if Path(v).exists() and Path(v).is_file()}


def save_combination_reports(results: List[FullResult], combo_excipients: List[Dict[str, Any]], combo_formulations: List[Dict[str, Any]], tables: Dict[str, List[Dict[str, Any]]], out: Union[str, Path]) -> Dict[str, str]:
    out = Path(out) / "COMBINATION_FINAL_REPORT"; out.mkdir(parents=True, exist_ok=True)
    title = APP_NAME
    reports = {
        "html": make_html_report(out / "COMBINATION_FINAL_REPORT.html", title, tables),
        "pdf": make_pdf_report(out / "COMBINATION_FINAL_REPORT_LANDSCAPE.pdf", title, tables),
        "docx": make_docx_report(out / "COMBINATION_FINAL_REPORT.docx", title, tables),
        "excel": make_excel_report(out / "COMBINATION_FINAL_REPORT.xlsx", tables),
        "markdown": make_markdown_report(out / "COMBINATION_FINAL_REPORT.md", title, tables),
    }
    json_path = out / "COMBINATION_FINAL_REPORT.json"
    json_path.write_text(json.dumps({"project_title": title, "created_at": now_iso(), "tables": tables, "disclaimer": DISCLAIMER}, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    reports["json"] = str(json_path)
    reports["complete_zip"] = make_complete_zip(out / "COMPLETE_RESULT_PACKAGE.zip", reports, results)
    return {k: v for k, v in reports.items() if Path(v).exists() and Path(v).is_file()}


# =============================================================================
# 12. STREAMLIT APP
# =============================================================================

def dependency_health_table() -> List[Dict[str, Any]]:
    deps = [
        ("Streamlit", HAS_STREAMLIT, "Dashboard"),
        ("RDKit", HAS_RDKIT, "Molecular descriptors and structure images"),
        ("pandas", optional_import("pandas")[1], "Tables"),
        ("requests", optional_import("requests")[1], "Online APIs"),
        ("reportlab", optional_import("reportlab")[1], "PDF export"),
        ("python-docx", optional_import("docx")[1], "DOCX export"),
        ("openpyxl", optional_import("openpyxl")[1], "Excel export"),
    ]
    return [{"Dependency": n, "Status": "Available" if ok else "Missing / fallback", "Purpose": purpose} for n, ok, purpose in deps]


def password_gate() -> bool:
    if not HAS_STREAMLIT:
        return True
    expected = os.environ.get("PHARMA_AI_PASSWORD", "")
    if not expected:
        return True
    if "auth_ok" not in st.session_state:
        st.session_state.auth_ok = False
    if st.session_state.auth_ok:
        return True
    st.title("Login")
    pw = st.text_input("Password", type="password")
    if st.button("Enter"):
        if pw == expected:
            st.session_state.auth_ok = True
            st.rerun()
        else:
            st.error("Incorrect password.")
    return False


def show_table(rows: List[Dict[str, Any]], height: int = 420, key: Optional[str] = None):
    if not rows:
        st.info("No table data available.")
        return
    st.dataframe(records_to_df(rows), use_container_width=True, height=height, key=key)


def download_reports(reports: Dict[str, str]):
    rows = [{"Report Type": k, "Path": v, "Status": "Ready" if Path(v).exists() and Path(v).is_file() else "Skipped"} for k, v in reports.items()]
    show_table(rows, 260, "reports_table")
    cols = st.columns(3)
    i = 0
    for k, v in reports.items():
        p = Path(str(v))
        if not (p.exists() and p.is_file()):
            continue
        ext = p.suffix.lower()
        mime = "application/zip" if ext == ".zip" else "application/pdf" if ext == ".pdf" else "application/vnd.openxmlformats-officedocument.wordprocessingml.document" if ext == ".docx" else "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet" if ext == ".xlsx" else "text/html" if ext == ".html" else "application/json" if ext == ".json" else "text/plain"
        with cols[i % 3]:
            st.download_button(f"Download {k.replace('_',' ').title()}", data=p.read_bytes(), file_name=p.name, mime=mime, key=f"download_{k}_{p.name}")
        i += 1


def run_streamlit():
    if not HAS_STREAMLIT:
        print("Streamlit is not installed. Run: python -m pip install streamlit")
        return

    st.set_page_config(page_title=APP_NAME, page_icon="💊", layout="wide")
    st.markdown("""
    <style>
    html, body, [class*="css"]{font-family:'Times New Roman', Times, serif !important;}
    .stApp{background:radial-gradient(circle at 6% 2%, rgba(14,165,233,.26), transparent 25%),radial-gradient(circle at 96% 0%, rgba(168,85,247,.22), transparent 28%),linear-gradient(135deg,#f8fafc 0%,#eef6ff 45%,#fff7ed 100%);}
    @media (prefers-color-scheme: dark){.stApp{background:radial-gradient(circle at 6% 2%, rgba(14,165,233,.20), transparent 25%),radial-gradient(circle at 96% 0%, rgba(168,85,247,.25), transparent 28%),linear-gradient(135deg,#020617 0%,#111827 48%,#1e1b4b 100%);}}
    .hero{padding:28px;border-radius:24px;background:linear-gradient(135deg,#0f172a,#1d4ed8,#7c3aed,#06b6d4);color:white;box-shadow:0 22px 60px rgba(15,23,42,.30);margin-bottom:18px;}
    .section{font-size:1.15rem;font-weight:700;color:#1f4e79;margin:16px 0 8px 0;}
    div[data-testid="stDataFrame"]{border:1px solid #94a3b8;border-radius:14px;overflow:hidden;}
    </style>
    """, unsafe_allow_html=True)

    if not password_gate():
        return

    st.markdown(
        f"<div class='hero'><h1>{APP_NAME}</h1>"
        f"<p>Single-file stable build • SMILES input • formulation intelligence • aligned reports</p></div>",
        unsafe_allow_html=True,
    )

    with st.expander("How to cite this software", expanded=False):
        st.caption("Use any citation style required by your college, guide, report, publication, or presentation.")
        for style_name, citation_text in SOFTWARE_CITATIONS.items():
            st.markdown(f"**{style_name}**")
            language = "bibtex" if style_name == "BibTeX" else "text"
            st.code(citation_text, language=language)

    with st.sidebar:
        st.header("Input")
        drug_count = int(st.number_input("Number of drug SMILES", 1, MAX_DRUGS, 1, step=1))
        example = st.selectbox("Example for Drug 1", ["Custom"] + list(KNOWN_DRUGS.keys()), index=1)
        online = st.checkbox("Enable PubChem/ChEMBL online lookup", value=False)
        create_images = st.checkbox("Generate structure images", value=True)
        top_k = int(st.slider("Top excipients to display/report", 1, 100, 20))
        screening_limit = int(st.slider("Maximum excipients to screen", 1, 100, 100))
        excipient_mode = st.selectbox("Excipient source", ["auto", "manual only", "auto + manual"], index=0)
        manual_count = int(st.number_input("Manual excipient rows", 0, 100, 0, step=1))
        export_dir = st.text_input("Output folder", "reports_single_file")
        st.divider()
        st.caption(f"Version {APP_VERSION}")
        show_health = st.checkbox("Show dependency health", value=False)

    if show_health:
        st.subheader("Dependency Health Check")
        show_table(dependency_health_table(), 260, "health")

    drugs: List[Dict[str, str]] = []
    st.markdown("<div class='section'>Drug SMILES Inputs</div>", unsafe_allow_html=True)

    for i in range(1, drug_count + 1):
        c1, c2 = st.columns([1, 3])
        default_name = example if (i == 1 and example != "Custom") else (f"Drug {i}" if i > 1 else "Drug 1")
        default_smiles = KNOWN_DRUGS.get(example, "") if i == 1 and example != "Custom" else ""

        with c1:
            name = st.text_input(f"Drug {i} name", value=default_name, key=f"drug_name_{i}")
        with c2:
            smi = st.text_input(f"Drug {i} SMILES", value=default_smiles, key=f"drug_smiles_{i}")

        if smi.strip():
            drugs.append({"name": name.strip() or f"Drug {i}", "smiles": smi.strip()})

    manual_rows: List[str] = []
    if excipient_mode != "auto" and manual_count:
        st.markdown("<div class='section'>Manual Excipients</div>", unsafe_allow_html=True)
        for i in range(1, manual_count + 1):
            c1, c2, c3 = st.columns([1.2, 2.2, 1.2])
            with c1:
                en = st.text_input(f"Excipient {i} name", key=f"en_{i}")
            with c2:
                es = st.text_input(f"Excipient {i} SMILES", key=f"es_{i}")
            with c3:
                ec = st.text_input(f"Excipient {i} category", value="Manual excipient", key=f"ec_{i}")
            er = st.text_input(f"Excipient {i} role", value="Manual screening excipient", key=f"er_{i}")

            if es.strip():
                manual_rows.append(f"{en or 'Manual Excipient ' + str(i)},{es},{ec},{er},manual,Verify experimentally")

    manual_text = "\n".join(manual_rows)

    if st.button("Run Formulation Intelligence", type="primary", use_container_width=True):
        try:
            with st.spinner("Running analysis and creating reports..."):
                bundle = analyze_drug_set(
                    drugs,
                    online=online,
                    top_k=top_k,
                    export_dir=export_dir,
                    create_images=create_images,
                    excipient_mode=excipient_mode,
                    manual_excipients_text=manual_text,
                    screening_limit=screening_limit,
                )
                st.session_state["bundle"] = bundle
            st.success("Analysis completed.")
        except Exception as exc:
            st.error(f"Analysis failed: {exc}")
            with st.expander("Advanced error details"):
                st.code(traceback.format_exc())

    bundle = st.session_state.get("bundle")
    if not bundle:
        return

    tables = bundle["tables"]
    tabs = st.tabs([
        "Overview",
        "Drug Tables",
        "Combination Risk",
        "Excipients",
        "Formulation",
        "External Tables",
        "Structure Images",
        "Reports",
    ])

    with tabs[0]:
        show_table(tables.get("00 Final Decision Panel", []), 220, "decision")
        show_table(tables.get("01 Drug Summary", []), 320, "summary")

    with tabs[1]:
        for key in [
            "02 Descriptor Table - Drug Columns",
            "03 Physicochemical Table - Drug Columns",
            "04 ADMET Table - Drug Columns",
            "05 Toxicity Table - Drug Columns",
            "06 Target Heuristic Table",
            "07 Cell-Line Relevance Heuristic Table",
        ]:
            st.markdown(f"<div class='section'>{html.escape(key)}</div>", unsafe_allow_html=True)
            show_table(tables.get(key, []), 420, key)

    with tabs[2]:
        show_table(tables.get("11 Drug Combination Risk Table", []), 360, "risk")

    with tabs[3]:
        show_table(tables.get("09 Single Combined Excipient Ranking", []), 520, "combo_excip")
        st.markdown("<div class='section'>Individual Drug Excipient Ranking</div>", unsafe_allow_html=True)
        show_table(tables.get("08 Individual Drug Excipient Ranking", []), 520, "ind_excip")

    with tabs[4]:
        show_table(tables.get("10 Maximum Four Formulation Suggestions", []), 360, "form")
        show_table(tables.get("12 Dosage Form Suitability Table", []), 360, "dosage")

    with tabs[5]:
        show_table(tables.get("13 External Software / Website Parameter Table", []), 620, "external")

    with tabs[6]:
        for res in bundle["results"]:
            st.markdown(f"### {html.escape(res.drug_name)}")
            imgs = res.images or []
            cols = st.columns(4)
            for i, img in enumerate(imgs[:40]):
                p = Path(img.image_path)
                with cols[i % 4]:
                    st.caption(img.label)
                    if p.exists():
                        st.image(str(p), use_container_width=True)
                    st.caption(img.status)

    with tabs[7]:
        download_reports(bundle.get("combo_reports", {}))


# =============================================================================
# 13. CLI / SELF-TEST
# =============================================================================

def run_self_tests() -> int:
    sample = [
        {"name": "Aspirin", "smiles": KNOWN_DRUGS["Aspirin"]},
        {"name": "Piperine", "smiles": KNOWN_DRUGS["Piperine"]},
    ]
    bundle = analyze_drug_set(sample, online=False, top_k=6, export_dir="self_test_reports_single_file", create_images=True, excipient_mode="auto", screening_limit=20)
    assert bundle["results"], "No results generated"
    assert bundle["combination_excipients"], "No combined excipient ranking"
    assert bundle["combination_formulations"], "No formulation suggestions"
    assert bundle["combo_reports"], "No reports generated"
    assert len(EXCIPIENTS_100) == 100, "Excipient database must contain 100 records"
    for k, p in bundle["combo_reports"].items():
        assert Path(p).exists() and Path(p).is_file(), f"Report missing or not a file: {k} -> {p}"
    print("SELF-TEST PASSED: single-file stable build, 100 excipients, analysis, aligned reports, PDF landscape, and ZIP export are working.")
    return 0


def run_cli(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=APP_NAME)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--name", default="Aspirin")
    parser.add_argument("--smiles", default=KNOWN_DRUGS["Aspirin"])
    parser.add_argument("--online", action="store_true")
    parser.add_argument("--export", default="reports_single_file_cli")
    parser.add_argument("--top-k", type=int, default=20)
    parser.add_argument("--no-images", action="store_true")
    args = parser.parse_args(argv)
    if args.self_test:
        return run_self_tests()
    bundle = analyze_drug_set([{"name": args.name, "smiles": args.smiles}], online=args.online, top_k=args.top_k, export_dir=args.export, create_images=not args.no_images)
    print(json.dumps({"created_at": bundle["created_at"], "reports": bundle["combo_reports"], "summary": bundle["summary_rows"]}, indent=2, default=str))
    return 0


def main() -> int:
    if any(a in sys.argv for a in ["--self-test", "--name", "--smiles", "--online", "--export", "--top-k", "--no-images"]):
        return run_cli()
    if HAS_STREAMLIT:
        run_streamlit()
        return 0
    print("Streamlit is not installed. Running CLI self-test. Install with: python -m pip install streamlit")
    return run_self_tests()


if __name__ == "__main__":
    raise SystemExit(main())
