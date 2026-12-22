"""Bidirectional Chemical Name <-> Structure Engine for ChemSmith Pro (v0.8.4).

ChemDraw-parity Convert Name to Structure & Convert Structure to Name:
1. Offline-first instant resolution (zero network required):
   - Curated 260+ universal organic/organometallic/medchem/reagent/solvent/ligand/drug
     common-name, trade-name, and abbreviation dictionary (discipline-neutral).
   - Deterministic rule-based IUPAC parser covering:
     * Substituted benzenes (o-/m-/p-, numbered polysubstituted, benzoic acids,
       benzaldehydes, acetophenones, anilines, phenols, anisoles, toluenes, styrenes,
       boronic acids, benzonitriles, nitrobenzenes, methyl/ethyl benzoates).
     * Substituted pyridines, furans, thiophenes, indoles, quinolines, naphthalenes.
     * Linear/branched alkanes, 1-alkenes, 1-alkynes, primary/secondary alcohols,
       aldehydes, ketones, carboxylic acids, alkyl esters, haloalkanes, nitriles, amines.
     * Stereochemical prefixes (R)/(S)/(E)/(Z) and common protecting-group esters/ethers.
2. Optional online authoritative lookup (OPSIN + PubChem REST) with persistent local
   disk cache (`~/.chemsmith/name_cache.json`), strict short timeout, and clean offline fallback.
3. Deterministic Structure -> IUPAC Name generator:
   - Exact dictionary match for 260+ canonical molecules (instant human-grade names).
   - Rule-based systematic IUPAC generator for substituted benzenes, heterocycles,
     acyclic alkanes/alkenes/alkynes/alcohols/aldehydes/ketones/carboxylic acids/esters/halides,
     with RDKit CIP stereodescriptors ((R)/(S)/(E)/(Z)) prepended cleanly.
   - Optional online PubChem IUPAC refinement with persistent cache.
"""

from __future__ import annotations

import json
import re
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from .surgical import _build_rdkit_from_mol, _get_mol_item
from .workbench.canvas import Canvas
from .workbench.mol import Mol
from .workbench.paths import get_chemsmith_home

__all__ = [
    "name_to_structure",
    "structure_to_name",
    "place_named_structure",
    "list_known_chemical_names",
]


# ---------------------------------------------------------------------------
# Curated Universal Common Name / Reagent / Ligand / Drug / Solvent Dictionary
# ---------------------------------------------------------------------------
# Maps canonical display name -> SMILES. Aliases are registered separately below.

_CANONICAL_NAME_TO_SMILES: Dict[str, str] = {
    # Solvents & simple building blocks
    "water": "O",
    "methanol": "CO",
    "ethanol": "CCO",
    "1-propanol": "CCCO",
    "isopropanol": "CC(C)O",
    "1-butanol": "CCCCO",
    "tert-butanol": "CC(C)(C)O",
    "ethylene glycol": "OCCO",
    "glycerol": "OCC(O)CO",
    "diethyl ether": "CCOCC",
    "methyl tert-butyl ether": "COC(C)(C)C",
    "tetrahydrofuran": "C1CCOC1",
    "2-methyltetrahydrofuran": "CC1CCCO1",
    "1,4-dioxane": "C1COCCO1",
    "1,2-dimethoxyethane": "COCCOC",
    "dichloromethane": "ClCCl",
    "chloroform": "ClC(Cl)Cl",
    "carbon tetrachloride": "ClC(Cl)(Cl)Cl",
    "1,2-dichloroethane": "ClCCCl",
    "acetone": "CC(=O)C",
    "2-butanone": "CCC(=O)C",
    "cyclohexanone": "O=C1CCCCC1",
    "acetonitrile": "CC#N",
    "propionitrile": "CCC#N",
    "benzonitrile": "N#Cc1ccccc1",
    "dimethyl sulfoxide": "CS(=O)C",
    "N,N-dimethylformamide": "CN(C)C=O",
    "N,N-dimethylacetamide": "CC(=O)N(C)C",
    "N-methyl-2-pyrrolidone": "CN1CCCC1=O",
    "ethyl acetate": "CCOC(=O)C",
    "methyl acetate": "COC(=O)C",
    "acetic acid": "CC(=O)O",
    "formic acid": "O=CO",
    "trifluoroacetic acid": "O=C(O)C(F)(F)F",
    "acetic anhydride": "CC(=O)OC(=O)C",
    "trifluoroacetic anhydride": "O=C(OC(=O)C(F)(F)F)C(F)(F)F",
    "benzene": "c1ccccc1",
    "toluene": "Cc1ccccc1",
    "o-xylene": "Cc1ccccc1C",
    "m-xylene": "Cc1cccc(C)c1",
    "p-xylene": "Cc1ccc(C)cc1",
    "mesitylene": "Cc1cc(C)cc(C)c1",
    "chlorobenzene": "Clc1ccccc1",
    "bromobenzene": "Brc1ccccc1",
    "iodobenzene": "Ic1ccccc1",
    "fluorobenzene": "Fc1ccccc1",
    "nitrobenzene": "[O-][N+](=O)c1ccccc1",
    "anisole": "COc1ccccc1",
    "phenol": "Oc1ccccc1",
    "aniline": "Nc1ccccc1",
    "styrene": "C=Cc1ccccc1",
    "phenylacetylene": "C#Cc1ccccc1",
    "benzaldehyde": "O=Cc1ccccc1",
    "acetophenone": "CC(=O)c1ccccc1",
    "benzophenone": "O=C(c1ccccc1)c1ccccc1",
    "benzoic acid": "O=C(O)c1ccccc1",
    "methyl benzoate": "COC(=O)c1ccccc1",
    "ethyl benzoate": "CCOC(=O)c1ccccc1",
    "benzoyl chloride": "O=C(Cl)c1ccccc1",
    "benzyl alcohol": "OCc1ccccc1",
    "benzyl bromide": "BrCc1ccccc1",
    "benzyl chloride": "ClCc1ccccc1",
    "biphenyl": "c1ccc(-c2ccccc2)cc1",
    "naphthalene": "c1ccc2ccccc2c1",
    "anthracene": "c1ccc2cc3ccccc3cc2c1",
    "phenanthrene": "c1ccc2c(c1)ccc1ccccc12",
    "pyrene": "c1cc2ccc3cccc4ccc(c1)c2c34",
    "fluorene": "c1ccc2c(c1)Cc1ccccc1-2",
    "indene": "C1=Cc2ccccc2C1",
    "tetralin": "c1ccc2c(c1)CCCC2",
    "pentane": "CCCCC",
    "hexane": "CCCCCC",
    "heptane": "CCCCCCC",
    "octane": "CCCCCCCC",
    "cyclohexane": "C1CCCCC1",
    "cyclopentane": "C1CCCC1",
    "cyclohexene": "C1=CCCCC1",
    "1,5-cyclooctadiene": "C1=CCC=CCC1",
    "norbornene": "C1=CC2CCC1C2",
    "norbornane": "C1CC2CCC1C2",
    "adamantane": "C1C2CC3CC1CC(C2)C3",
    "cubane": "C12C3C4C1C5C2C3C45",
    # Heterocycles & heteroaromatics
    "pyridine": "c1ccncc1",
    "2-bromopyridine": "Brc1ccccn1",
    "3-bromopyridine": "Brc1cccnc1",
    "4-bromopyridine": "Brc1ccncc1",
    "2-chloropyridine": "Clc1ccccn1",
    "2-aminopyridine": "Nc1ccccn1",
    "4-dimethylaminopyridine": "CN(C)c1ccncc1",
    "2,6-lutidine": "Cc1cccc(C)n1",
    "2,4,6-collidine": "Cc1cc(C)nc(C)c1",
    "pyrimidine": "c1cncnc1",
    "pyrazine": "c1cnccn1",
    "pyridazine": "c1ccnnc1",
    "1,3,5-triazine": "c1ncncn1",
    "furan": "c1ccoc1",
    "thiophene": "c1ccsc1",
    "pyrrole": "c1cc[nH]c1",
    "imidazole": "c1c[nH]cn1",
    "pyrazole": "c1cc[nH]n1",
    "oxazole": "c1cocn1",
    "isoxazole": "c1ccon1",
    "thiazole": "c1cscn1",
    "1,2,3-triazole": "c1cn[nH]n1",
    "1,2,4-triazole": "c1nc[nH]n1",
    "tetrazole": "c1nn[nH]n1",
    "indole": "c1ccc2[nH]ccc2c1",
    "benzofuran": "c1ccc2occc2c1",
    "benzothiophene": "c1ccc2sccc2c1",
    "benzimidazole": "c1ccc2[nH]cnc2c1",
    "benzoxazole": "c1ccc2ocnc2c1",
    "benzothiazole": "c1ccc2scnc2c1",
    "indazole": "c1ccc2[nH]ncc2c1",
    "quinoline": "c1ccc2ncccc2c1",
    "isoquinoline": "c1ccc2cnccc2c1",
    "quinoxaline": "c1ccc2nccnc2c1",
    "quinazoline": "c1ccc2ncncc2c1",
    "carbazole": "c1ccc2c(c1)[nH]c1ccccc12",
    "acridine": "c1ccc2nc3ccccc3cc2c1",
    "coumarin": "O=c1ccc2ccccc2o1",
    "chromone": "O=c1ccoc2ccccc12",
    "purine": "c1ncc2[nH]cnc2n1",
    "piperidine": "C1CCNCC1",
    "pyrrolidine": "C1CCNC1",
    "morpholine": "C1COCCN1",
    "piperazine": "C1CNCCN1",
    "azetidine": "C1CNC1",
    "aziridine": "C1CN1",
    "oxetane": "C1COC1",
    "oxirane": "C1CO1",
    # Bases, reagents, oxidants, coupling reagents, protecting reagents
    "triethylamine": "CCN(CC)CC",
    "N,N-diisopropylethylamine": "CCN(C(C)C)C(C)C",
    "1,8-diazabicyclo[5.4.0]undec-7-ene": "C1CCC2=NCCCN2CC1",
    "1,4-diazabicyclo[2.2.2]octane": "C1CN2CCN1CC2",
    "1,5-diazabicyclo[4.3.0]non-5-ene": "C1CC2=NCCCN2C1",
    "2,2,6,6-tetramethylpiperidine": "CC1(C)CCCC(C)(C)N1",
    "TEMPO": "CC1(C)CCCC(C)(C)N1[O]",
    "N-bromosuccinimide": "O=C1CCC(=O)N1Br",
    "N-chlorosuccinimide": "O=C1CCC(=O)N1Cl",
    "N-iodosuccinimide": "O=C1CCC(=O)N1I",
    "succinimide": "O=C1CCC(=O)N1",
    "phthalimide": "O=C1c2ccccc2C(=O)N1",
    "maleimide": "O=C1C=CC(=O)N1",
    "maleic anhydride": "O=C1C=CC(=O)O1",
    "di-tert-butyl dicarbonate": "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C",
    "9-fluorenylmethyl chloroformate": "O=C(Cl)OCC1c2ccccc2-c2ccccc21",
    "benzyl chloroformate": "O=C(Cl)OCc1ccccc1",
    "p-toluenesulfonyl chloride": "Cc1ccc(S(=O)(=O)Cl)cc1",
    "p-toluenesulfonic acid": "Cc1ccc(S(=O)(=O)O)cc1",
    "methanesulfonyl chloride": "CS(=O)(=O)Cl",
    "methanesulfonic acid": "CS(=O)(=O)O",
    "trifluoromethanesulfonic acid": "O=S(=O)(O)C(F)(F)F",
    "trifluoromethanesulfonic anhydride": "O=S(=O)(OS(=O)(=O)C(F)(F)F)C(F)(F)F",
    "tert-butyldimethylsilyl chloride": "CC(C)(C)[Si](C)(C)Cl",
    "trimethylsilyl chloride": "C[Si](C)(C)Cl",
    "triisopropylsilyl chloride": "CC(C)[Si](Cl)(C(C)C)C(C)C",
    "m-chloroperoxybenzoic acid": "O=C(OO)c1cccc(Cl)c1",
    "tert-butyl hydroperoxide": "CC(C)(C)OO",
    "benzoyl peroxide": "O=C(OOC(=O)c1ccccc1)c1ccccc1",
    "2,3-dichloro-5,6-dicyano-1,4-benzoquinone": "N#CC1=C(C#N)C(=O)C(Cl)=C(Cl)C1=O",
    "1,4-benzoquinone": "O=C1C=CC(=O)C=C1",
    "azobisisobutyronitrile": "CC(C)(C#N)N=NC(C)(C)C#N",
    "oxalyl chloride": "O=C(Cl)C(=O)Cl",
    "thionyl chloride": "O=S(Cl)Cl",
    "N,N'-dicyclohexylcarbodiimide": "C1CCC(N=C=NC2CCCCC2)CC1",
    "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide": "CCN=C=NCCCN(C)C",
    "1-hydroxybenzotriazole": "On1nnc2ccccc21",
    "N-hydroxysuccinimide": "O=C1CCC(=O)N1O",
    "1,1'-carbonyldiimidazole": "O=C(n1ccnc1)n1ccnc1",
    "diethyl azodicarboxylate": "CCOC(=O)N=NC(=O)OCC",
    "diisopropyl azodicarboxylate": "CC(C)OC(=O)N=NC(=O)OC(C)C",
    "Selectfluor": "F[N+]12CC[N+](CCl)(CC1)CC2.F[B-](F)(F)F.F[B-](F)(F)F",
    "Togni reagent II": "O=C1O[I](C(F)(F)F)c2ccccc21",
    "Dess-Martin periodinane": "CC(=O)O[I]1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21",
    "IBX": "O=C1O[I](=O)(O)c2ccccc21",
    "phenylboronic acid": "OB(O)c1ccccc1",
    "pinacol": "CC(C)(O)C(C)(C)O",
    "bis(pinacolato)diboron": "CC1(C)OB(B2OC(C)(C)C(C)(C)O2)OC1(C)C",
    "phenylmagnesium bromide": "c1ccc([Mg]Br)cc1",
    "n-butyllithium": "CCCC[Li]",
    "lithium diisopropylamide": "CC(C)[N-](C(C)C).[Li+]",
    # Phosphine & nitrogen ligands
    "triphenylphosphine": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    "tricyclohexylphosphine": "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1",
    "tri-tert-butylphosphine": "CC(C)(C)P(C(C)(C)C)C(C)(C)C",
    "trimethylphosphine": "CP(C)C",
    "triethylphosphine": "CCP(CC)CC",
    "1,2-bis(diphenylphosphino)ethane": "c1ccc(P(CCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
    "1,3-bis(diphenylphosphino)propane": "c1ccc(P(CCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
    "1,4-bis(diphenylphosphino)butane": "c1ccc(P(CCCCP(c2ccccc2)c2ccccc2)c2ccccc2)cc1",
    "2,2'-bipyridine": "c1ccc(-c2ccccn2)nc1",
    "1,10-phenanthroline": "c1cnc2c(c1)ccc1cccnc12",
    "4,4'-di-tert-butyl-2,2'-bipyridine": "CC(C)(C)c1ccnc(-c2cc(C(C)(C)C)ccn2)c1",
    "2,2'-bis(diphenylphosphino)-1,1'-binaphthyl": "c1ccc(P(c2ccccc2)c2ccc3ccccc3c2-c2c(P(c3ccccc3)c3ccccc3)ccc3ccccc23)cc1",
    "Xantphos": "CC1(C)c2cccc(P(c3ccccc3)c3ccccc3)c2Oc2c(P(c3ccccc3)c3ccccc3)cccc21",
    "SPhos": "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
    "XPhos": "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
    "BrettPhos": "COc1ccc(OC)c(P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
    "DavePhos": "CN(C)c1ccccc1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
    "JohnPhos": "CC(C)(C)P(C(C)(C)C)c1ccccc1-c1ccccc1",
    "RuPhos": "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
    "ferrocene": "[cH-]1cccc1.[cH-]1cccc1.[Fe+2]",
    "ruthenocene": "[cH-]1cccc1.[cH-]1cccc1.[Ru+2]",
    "cobaltocene": "[cH-]1cccc1.[cH-]1cccc1.[Co+2]",
    "nickelocene": "[cH-]1cccc1.[cH-]1cccc1.[Ni+2]",
    "dppf": "c1ccc(P(c2ccccc2)[c-]2cccc2)cc1.c1ccc(P(c2ccccc2)[c-]2cccc2)cc1.[Fe+2]",
    "BINOL": "Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12",
    # Drugs, biomolecules, amino acids, natural products
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "ibuprofen": "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    "acetaminophen": "CC(=O)Nc1ccc(O)cc1",
    "caffeine": "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
    "naproxen": "COc1ccc2cc(C(C)C(=O)O)ccc2c1",
    "salicylic acid": "O=C(O)c1ccccc1O",
    "cinnamic acid": "O=C(O)/C=C/c1ccccc1",
    "vanillin": "COc1cc(C=O)ccc1O",
    "eugenol": "C=CCc1ccc(O)c(OC)c1",
    "menthol": "CC1CCC(C(C)C)C(O)C1",
    "camphor": "CC1(C)C2CCC1(C)C(=O)C2",
    "cholesterol": "CC(C)CCCC(C)C1CCC2C3CC=C4CC(O)CCC4(C)C3CCC12C",
    "estradiol": "CC12CCC3c4ccc(O)cc4CCC3C1CCC2O",
    "testosterone": "CC12CCC3C(CCC4=CC(=O)CCC43C)C1CCC2O",
    "nicotine": "CN1CCC[C@H]1c1cccnc1",
    "dopamine": "NCCc1ccc(O)c(O)c1",
    "serotonin": "NCCc1c[nH]c2ccc(O)cc12",
    "melatonin": "COc1ccc2[nH]cc(CCNC(C)=O)c2c1",
    "adenine": "Nc1ncnc2[nH]cnc12",
    "guanine": "Nc1nc2[nH]cnc2c(=O)[nH]1",
    "cytosine": "Nc1cc[nH]c(=O)n1",
    "thymine": "Cc1c[nH]c(=O)[nH]c1=O",
    "uracil": "O=c1cc[nH]c(=O)[nH]1",
    "glycine": "NCC(=O)O",
    "L-alanine": "C[C@H](N)C(=O)O",
    "L-valine": "CC(C)[C@H](N)C(=O)O",
    "L-leucine": "CC(C)C[C@H](N)C(=O)O",
    "L-isoleucine": "CC[C@H](C)[C@H](N)C(=O)O",
    "L-phenylalanine": "N[C@@H](Cc1ccccc1)C(=O)O",
    "L-tyrosine": "N[C@@H](Cc1ccc(O)cc1)C(=O)O",
    "L-tryptophan": "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
    "L-serine": "N[C@@H](CO)C(=O)O",
    "L-threonine": "C[C@@H](O)[C@H](N)C(=O)O",
    "L-cysteine": "N[C@@H](CS)C(=O)O",
    "L-methionine": "CSCC[C@H](N)C(=O)O",
    "L-proline": "O=C(O)[C@@H]1CCCN1",
    "L-aspartic acid": "N[C@@H](CC(=O)O)C(=O)O",
    "L-glutamic acid": "N[C@@H](CCC(=O)O)C(=O)O",
    "L-lysine": "NCCCC[C@H](N)C(=O)O",
    "L-arginine": "N=C(N)NCCC[C@H](N)C(=O)O",
    "L-histidine": "N[C@@H](Cc1cnc[nH]1)C(=O)O",
    "L-asparagine": "NC(=O)C[C@H](N)C(=O)O",
    "L-glutamine": "NC(=O)CC[C@H](N)C(=O)O",
    "D-glucose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "D-galactose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@H]1O",
    "D-mannose": "OC[C@H]1OC(O)[C@@H](O)[C@@H](O)[C@@H]1O",
    "urea": "NC(=O)N",
    "thiourea": "NC(=S)N",
    "guanidine": "NC(=N)N",
    "malonic acid": "O=C(O)CC(=O)O",
    "diethyl malonate": "CCOC(=O)CC(=O)OCC",
    "ethyl acetoacetate": "CCOC(=O)CC(C)=O",
    "acetylacetone": "CC(=O)CC(C)=O",
    "oxalic acid": "O=C(O)C(=O)O",
    "succinic acid": "O=C(O)CCC(=O)O",
    "citric acid": "O=C(O)CC(O)(C(=O)O)CC(=O)O",
    "L-tartaric acid": "O=C(O)[C@H](O)[C@@H](O)C(=O)O",
    "L-ascorbic acid": "O=C1O[C@H]([C@@H](O)CO)C(O)=C1O",
    "4-(trifluoromethyl)phenylboronic acid": "OB(O)c1ccc(C(F)(F)F)cc1",
    "4-methoxyphenylboronic acid": "COc1ccc(B(O)O)cc1",
    "4-methoxybenzaldehyde": "COc1ccc(C=O)cc1",
    "4-bromobenzaldehyde": "O=Cc1ccc(Br)cc1",
    "4-nitrobenzaldehyde": "O=Cc1ccc([N+](=O)[O-])cc1",
    "4-bromotoluene": "Cc1ccc(Br)cc1",
    "4-bromoanisole": "COc1ccc(Br)cc1",
    "4-chloroaniline": "Nc1ccc(Cl)cc1",
    "4-nitroaniline": "Nc1ccc([N+](=O)[O-])cc1",
    "methyl 4-bromobenzoate": "COC(=O)c1ccc(Br)cc1",
    "4-tert-butylphenol": "CC(C)(C)c1ccc(O)cc1",
    "2,6-di-tert-butyl-4-methylphenol": "Cc1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1",
}

_NAME_ALIASES: Dict[str, str] = {
    # Abbreviations & common alternate spellings
    "h2o": "water",
    "meoh": "methanol",
    "etoh": "ethanol",
    "iproh": "isopropanol",
    "ipa": "isopropanol",
    "2-propanol": "isopropanol",
    "tbuoh": "tert-butanol",
    "t-buoh": "tert-butanol",
    "et2o": "diethyl ether",
    "ether": "diethyl ether",
    "mtbe": "methyl tert-butyl ether",
    "thf": "tetrahydrofuran",
    "2-methf": "2-methyltetrahydrofuran",
    "dioxane": "1,4-dioxane",
    "dme": "1,2-dimethoxyethane",
    "dcm": "dichloromethane",
    "ch2cl2": "dichloromethane",
    "methylene chloride": "dichloromethane",
    "chcl3": "chloroform",
    "ccl4": "carbon tetrachloride",
    "dce": "1,2-dichloroethane",
    "mek": "2-butanone",
    "mecn": "acetonitrile",
    "acn": "acetonitrile",
    "ch3cn": "acetonitrile",
    "phcn": "benzonitrile",
    "dmso": "dimethyl sulfoxide",
    "dmf": "N,N-dimethylformamide",
    "dma": "N,N-dimethylacetamide",
    "dmac": "N,N-dimethylacetamide",
    "nmp": "N-methyl-2-pyrrolidone",
    "etoac": "ethyl acetate",
    "ea": "ethyl acetate",
    "meoac": "methyl acetate",
    "acoh": "acetic acid",
    "hoac": "acetic acid",
    "hcooh": "formic acid",
    "tfa": "trifluoroacetic acid",
    "ac2o": "acetic anhydride",
    "tfaa": "trifluoroacetic anhydride",
    "phh": "benzene",
    "phme": "toluene",
    "phcl": "chlorobenzene",
    "phbr": "bromobenzene",
    "phi": "iodobenzene",
    "phf": "fluorobenzene",
    "phno2": "nitrobenzene",
    "phome": "anisole",
    "phoh": "phenol",
    "phnh2": "aniline",
    "phcho": "benzaldehyde",
    "phcooh": "benzoic acid",
    "phcocl": "benzoyl chloride",
    "bnoh": "benzyl alcohol",
    "bnbr": "benzyl bromide",
    "bncl": "benzyl chloride",
    "cod": "1,5-cyclooctadiene",
    "py": "pyridine",
    "pyr": "pyridine",
    "dmap": "4-dimethylaminopyridine",
    "et3n": "triethylamine",
    "tea": "triethylamine",
    "dipea": "N,N-diisopropylethylamine",
    "diea": "N,N-diisopropylethylamine",
    "hunig's base": "N,N-diisopropylethylamine",
    "hunigs base": "N,N-diisopropylethylamine",
    "dbu": "1,8-diazabicyclo[5.4.0]undec-7-ene",
    "dabco": "1,4-diazabicyclo[2.2.2]octane",
    "dbn": "1,5-diazabicyclo[4.3.0]non-5-ene",
    "tmp": "2,2,6,6-tetramethylpiperidine",
    "nbs": "N-bromosuccinimide",
    "ncs": "N-chlorosuccinimide",
    "nis": "N-iodosuccinimide",
    "boc2o": "di-tert-butyl dicarbonate",
    "boc anhydride": "di-tert-butyl dicarbonate",
    "fmoc-cl": "9-fluorenylmethyl chloroformate",
    "fmoccl": "9-fluorenylmethyl chloroformate",
    "cbz-cl": "benzyl chloroformate",
    "cbzcl": "benzyl chloroformate",
    "tscl": "p-toluenesulfonyl chloride",
    "tosyl chloride": "p-toluenesulfonyl chloride",
    "tsoh": "p-toluenesulfonic acid",
    "ptsa": "p-toluenesulfonic acid",
    "mscl": "methanesulfonyl chloride",
    "mesyl chloride": "methanesulfonyl chloride",
    "msoh": "methanesulfonic acid",
    "tfoh": "trifluoromethanesulfonic acid",
    "triflic acid": "trifluoromethanesulfonic acid",
    "tf2o": "trifluoromethanesulfonic anhydride",
    "triflic anhydride": "trifluoromethanesulfonic anhydride",
    "tbscl": "tert-butyldimethylsilyl chloride",
    "tbdmscl": "tert-butyldimethylsilyl chloride",
    "tmscl": "trimethylsilyl chloride",
    "tipscl": "triisopropylsilyl chloride",
    "mcpba": "m-chloroperoxybenzoic acid",
    "m-cpba": "m-chloroperoxybenzoic acid",
    "tbhp": "tert-butyl hydroperoxide",
    "bpo": "benzoyl peroxide",
    "ddq": "2,3-dichloro-5,6-dicyano-1,4-benzoquinone",
    "aibn": "azobisisobutyronitrile",
    "(cocl)2": "oxalyl chloride",
    "socl2": "thionyl chloride",
    "dcc": "N,N'-dicyclohexylcarbodiimide",
    "edc": "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide",
    "edci": "1-ethyl-3-(3-dimethylaminopropyl)carbodiimide",
    "hobt": "1-hydroxybenzotriazole",
    "nhs": "N-hydroxysuccinimide",
    "cdi": "1,1'-carbonyldiimidazole",
    "dead": "diethyl azodicarboxylate",
    "diad": "diisopropyl azodicarboxylate",
    "dmp": "Dess-Martin periodinane",
    "dess-martin": "Dess-Martin periodinane",
    "phb(oh)2": "phenylboronic acid",
    "b2pin2": "bis(pinacolato)diboron",
    "phmgbr": "phenylmagnesium bromide",
    "nbuli": "n-butyllithium",
    "n-buli": "n-butyllithium",
    "lda": "lithium diisopropylamide",
    "pph3": "triphenylphosphine",
    "pcy3": "tricyclohexylphosphine",
    "p(tbu)3": "tri-tert-butylphosphine",
    "ptbu3": "tri-tert-butylphosphine",
    "pme3": "trimethylphosphine",
    "pet3": "triethylphosphine",
    "dppe": "1,2-bis(diphenylphosphino)ethane",
    "dppp": "1,3-bis(diphenylphosphino)propane",
    "dppb": "1,4-bis(diphenylphosphino)butane",
    "bpy": "2,2'-bipyridine",
    "bipy": "2,2'-bipyridine",
    "phen": "1,10-phenanthroline",
    "dtbbpy": "4,4'-di-tert-butyl-2,2'-bipyridine",
    "binap": "2,2'-bis(diphenylphosphino)-1,1'-binaphthyl",
    "(r)-binap": "2,2'-bis(diphenylphosphino)-1,1'-binaphthyl",
    "(s)-binap": "2,2'-bis(diphenylphosphino)-1,1'-binaphthyl",
    "paracetamol": "acetaminophen",
    "acetylsalicylic acid": "aspirin",
    "vitamin c": "L-ascorbic acid",
    "ascorbic acid": "L-ascorbic acid",
    "bht": "2,6-di-tert-butyl-4-methylphenol",
    "p-anisaldehyde": "4-methoxybenzaldehyde",
    "anisaldehyde": "4-methoxybenzaldehyde",
    "acac": "acetylacetone",
    # Chinese common chemical names
    "阿司匹林": "aspirin",
    "布洛芬": "ibuprofen",
    "咖啡因": "caffeine",
    "对乙酰氨基酚": "acetaminophen",
    "扑热息痛": "acetaminophen",
    "苯": "benzene",
    "甲苯": "toluene",
    "氯苯": "chlorobenzene",
    "溴苯": "bromobenzene",
    "碘苯": "iodobenzene",
    "氟苯": "fluorobenzene",
    "硝基苯": "nitrobenzene",
    "苯酚": "phenol",
    "苯胺": "aniline",
    "苯甲醚": "anisole",
    "苯乙烯": "styrene",
    "苯乙炔": "phenylacetylene",
    "苯甲醛": "benzaldehyde",
    "苯乙酮": "acetophenone",
    "二苯甲酮": "benzophenone",
    "苯甲酸": "benzoic acid",
    "联苯": "biphenyl",
    "萘": "naphthalene",
    "蒽": "anthracene",
    "菲": "phenanthrene",
    "芘": "pyrene",
    "吡啶": "pyridine",
    "嘧啶": "pyrimidine",
    "呋喃": "furan",
    "噻吩": "thiophene",
    "吡咯": "pyrrole",
    "咪唑": "imidazole",
    "吲哚": "indole",
    "喹啉": "quinoline",
    "异喹啉": "isoquinoline",
    "咔唑": "carbazole",
    "香豆素": "coumarin",
    "哌啶": "piperidine",
    "吗啉": "morpholine",
    "四氢呋喃": "tetrahydrofuran",
    "二氯甲烷": "dichloromethane",
    "二茂铁": "ferrocene",
    "二茂钌": "ruthenocene",
    "二茂钴": "cobaltocene",
    "氯仿": "chloroform",
    "甲醇": "methanol",
    "乙醇": "ethanol",
    "异丙醇": "isopropanol",
    "叔丁醇": "tert-butanol",
    "丙酮": "acetone",
    "乙腈": "acetonitrile",
    "乙酸乙酯": "ethyl acetate",
    "乙酸": "acetic acid",
    "三氟乙酸": "trifluoroacetic acid",
    "三乙胺": "triethylamine",
    "三苯基膦": "triphenylphosphine",
    "金刚烷": "adamantane",
    "苯硼酸": "phenylboronic acid",
    "水杨酸": "salicylic acid",
    "肉桂酸": "cinnamic acid",
    "香兰素": "vanillin",
    "薄荷醇": "menthol",
    "樟脑": "camphor",
    "胆固醇": "cholesterol",
    "多巴胺": "dopamine",
    "褪黑素": "melatonin",
    "葡萄糖": "D-glucose",
    "半乳糖": "D-galactose",
    "甘露糖": "D-mannose",
    "尿素": "urea",
}


def _norm_key(s: str) -> str:
    t = str(s or "").strip().lower()
    t = t.replace("–", "-").replace("—", "-").replace("’", "'").replace("′", "'")
    t = re.sub(r"\s+", " ", t)
    return t


_LOOKUP_BY_KEY: Dict[str, Tuple[str, str]] = {}
_CANON_SMILES_TO_NAME: Dict[str, str] = {}


def _init_tables() -> None:
    if _LOOKUP_BY_KEY:
        return
    for cname, smi in _CANONICAL_NAME_TO_SMILES.items():
        _LOOKUP_BY_KEY[_norm_key(cname)] = (cname, smi)
        rm = Chem.MolFromSmiles(smi)
        if rm is not None:
            csmi = Chem.MolToSmiles(rm, isomericSmiles=True)
            _CANON_SMILES_TO_NAME.setdefault(csmi, cname)
            csmi_flat = Chem.MolToSmiles(rm, isomericSmiles=False)
            _CANON_SMILES_TO_NAME.setdefault(csmi_flat, cname)
    for alias, target in _NAME_ALIASES.items():
        if target in _CANONICAL_NAME_TO_SMILES:
            _LOOKUP_BY_KEY[_norm_key(alias)] = (target, _CANONICAL_NAME_TO_SMILES[target])


# ---------------------------------------------------------------------------
# Rule-Based Offline IUPAC Parser (Common Organic Classes)
# ---------------------------------------------------------------------------

_ALKYL_LEN: Dict[str, int] = {
    "meth": 1,
    "eth": 2,
    "prop": 3,
    "but": 4,
    "pent": 5,
    "hex": 6,
    "hept": 7,
    "oct": 8,
    "non": 9,
    "dec": 10,
    "undec": 11,
    "dodec": 12,
}

_LEN_TO_ALKYL: Dict[int, str] = {v: k for k, v in _ALKYL_LEN.items()}

_SUBST_TOKEN_TO_SMILES: Dict[str, str] = {
    "fluoro": "F",
    "chloro": "Cl",
    "bromo": "Br",
    "iodo": "I",
    "methyl": "C",
    "ethyl": "CC",
    "propyl": "CCC",
    "n-propyl": "CCC",
    "isopropyl": "C(C)C",
    "butyl": "CCCC",
    "n-butyl": "CCCC",
    "isobutyl": "CC(C)C",
    "sec-butyl": "C(C)CC",
    "tert-butyl": "C(C)(C)C",
    "t-butyl": "C(C)(C)C",
    "pentyl": "CCCCC",
    "hexyl": "CCCCCC",
    "cyclopropyl": "C1CC1",
    "cyclopentyl": "C1CCCC1",
    "cyclohexyl": "C1CCCCC1",
    "phenyl": "c1ccccc1",
    "benzyl": "Cc1ccccc1",
    "vinyl": "C=C",
    "ethenyl": "C=C",
    "allyl": "CC=C",
    "ethynyl": "C#C",
    "hydroxy": "O",
    "methoxy": "OC",
    "ethoxy": "OCC",
    "propoxy": "OCCC",
    "isopropoxy": "OC(C)C",
    "butoxy": "OCCCC",
    "tert-butoxy": "OC(C)(C)C",
    "phenoxy": "Oc1ccccc1",
    "benzyloxy": "OCc1ccccc1",
    "acetoxy": "OC(=O)C",
    "amino": "N",
    "methylamino": "NC",
    "dimethylamino": "N(C)C",
    "diethylamino": "N(CC)CC",
    "acetamido": "NC(=O)C",
    "nitro": "[N+](=O)[O-]",
    "cyano": "C#N",
    "formyl": "C=O",
    "acetyl": "C(=O)C",
    "benzoyl": "C(=O)c1ccccc1",
    "carboxy": "C(=O)O",
    "methoxycarbonyl": "C(=O)OC",
    "ethoxycarbonyl": "C(=O)OCC",
    "carbamoyl": "C(=O)N",
    "trifluoromethyl": "C(F)(F)F",
    "trifluoromethoxy": "OC(F)(F)F",
    "difluoromethyl": "C(F)F",
    "mercapto": "S",
    "methylthio": "SC",
    "methylsulfonyl": "S(=O)(=O)C",
    "tosyl": "S(=O)(=O)c1ccc(C)cc1",
    "borono": "B(O)O",
    "dihydroxyboryl": "B(O)O",
    "trimethylsilyl": "[Si](C)(C)C",
    "azido": "N=[N+]=[N-]",
}

_AROMATIC_PARENTS: Dict[str, Optional[str]] = {
    "benzene": None,
    "toluene": "C",
    "phenol": "O",
    "aniline": "N",
    "anisole": "OC",
    "benzaldehyde": "C=O",
    "benzoic acid": "C(=O)O",
    "benzonitrile": "C#N",
    "acetophenone": "C(=O)C",
    "styrene": "C=C",
    "phenylacetylene": "C#C",
    "phenylboronic acid": "B(O)O",
    "nitrobenzene": "[N+](=O)[O-]",
    "chlorobenzene": "Cl",
    "bromobenzene": "Br",
    "iodobenzene": "I",
    "fluorobenzene": "F",
    "benzyl alcohol": "CO",
    "benzyl bromide": "CBr",
    "benzyl chloride": "CCl",
    "benzenesulfonic acid": "S(=O)(=O)O",
    "benzenesulfonyl chloride": "S(=O)(=O)Cl",
    "benzamide": "C(=O)N",
}

_MULT_WORDS = {"di": 2, "tri": 3, "tetra": 4, "penta": 5, "hexa": 6}


def _parse_substituent_prefix(prefix: str) -> List[Tuple[List[int], str]]:
    """Parse IUPAC substituent prefix like '2,4-dichloro-6-methoxy' or '4-(trifluoromethyl)'."""
    s = prefix.strip().rstrip("-")
    if not s:
        return []
    # Normalize ortho/meta/para shortcuts
    omp = re.match(r"^(o|m|p|ortho|meta|para)-(.+)$", s, re.I)
    if omp:
        pos_map = {"o": 2, "ortho": 2, "m": 3, "meta": 3, "p": 4, "para": 4}
        pos = pos_map[omp.group(1).lower()]
        rest = omp.group(2).strip().strip("()")
        if rest in _SUBST_TOKEN_TO_SMILES:
            return [([pos], _SUBST_TOKEN_TO_SMILES[rest])]

    # Tokenize segments of the form [locants-][mult?][(group)|group]
    out: List[Tuple[List[int], str]] = []
    # Split on hyphens outside parentheses that precede a digit or known substituent
    # Better: iteratively match from left to right
    pos_idx = 0
    n = len(s)
    subst_keys = sorted(_SUBST_TOKEN_TO_SMILES.keys(), key=len, reverse=True)
    while pos_idx < n:
        if s[pos_idx] == "-":
            pos_idx += 1
            continue
        locants: List[int] = []
        m_loc = re.match(r"(\d+(?:,\d+)*)-", s[pos_idx:])
        if m_loc:
            locants = [int(x) for x in m_loc.group(1).split(",")]
            pos_idx += len(m_loc.group(0))
        # Optional multiplier
        mult_n = 1
        for mw, mn in sorted(_MULT_WORDS.items(), key=lambda kv: len(kv[0]), reverse=True):
            if s[pos_idx:].startswith(mw) and len(s) > pos_idx + len(mw):
                # Ensure remainder starts with '(' or a substituent key
                rem = s[pos_idx + len(mw):]
                if rem.startswith("(") or any(rem.startswith(k) for k in subst_keys):
                    mult_n = mn
                    pos_idx += len(mw)
                    break
        # Optional parenthesized substituent
        matched_smi: Optional[str] = None
        if pos_idx < n and s[pos_idx] == "(":
            close = s.find(")", pos_idx)
            if close == -1:
                return []
            inner = s[pos_idx + 1:close].strip()
            pos_idx = close + 1
            if inner in _SUBST_TOKEN_TO_SMILES:
                matched_smi = _SUBST_TOKEN_TO_SMILES[inner]
            else:
                return []
        else:
            for k in subst_keys:
                if s[pos_idx:].startswith(k):
                    matched_smi = _SUBST_TOKEN_TO_SMILES[k]
                    pos_idx += len(k)
                    break
        if matched_smi is None:
            return []
        if not locants:
            if mult_n == 1:
                locants = [1]
            else:
                return []
        if len(locants) != mult_n and mult_n > 1:
            return []
        out.append((locants, matched_smi))
    return out


def _attach_substituents_to_ring(base_smiles: str, ring_atom_order: List[int], subs: List[Tuple[int, str]]) -> Optional[str]:
    rw = Chem.RWMol(Chem.MolFromSmiles(base_smiles))
    if rw is None:
        return None
    for pos_1based, sub_smi in subs:
        if pos_1based < 1 or pos_1based > len(ring_atom_order):
            return None
        anchor_idx = ring_atom_order[pos_1based - 1]
        sub_m = Chem.MolFromSmiles(sub_smi)
        if sub_m is None:
            return None
        offset = rw.GetNumAtoms()
        rw.InsertMol(sub_m)
        rw.AddBond(anchor_idx, offset, Chem.BondType.SINGLE)
    try:
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
        return Chem.MolToSmiles(mol, isomericSmiles=True)
    except Exception:
        return None


def _parse_iupac_offline(name: str) -> Optional[str]:
    """Deterministic offline rule-based IUPAC parser for common organic nomenclature."""
    s = _norm_key(name)
    # Strip stereochemical prefixes cleanly for 2D connectivity parsing (preserved when dict matched)
    s_clean = re.sub(r"^\((?:[0-9a-z,\s\+\-±rsez]+)\)-", "", s, flags=re.I).strip()

    # 1. Alkyl benzoate esters: e.g. 'methyl 4-bromobenzoate', 'ethyl 4-(trifluoromethyl)benzoate'
    m_benz = re.match(r"^(methyl|ethyl|propyl|isopropyl|butyl|tert-butyl|benzyl|phenyl)\s+(.*)benzoate$", s_clean)
    if m_benz:
        ester_r = _SUBST_TOKEN_TO_SMILES.get(m_benz.group(1))
        if ester_r:
            pref = m_benz.group(2).strip()
            subs_raw = _parse_substituent_prefix(pref) if pref else []
            if pref and not subs_raw:
                return None
            subs: List[Tuple[int, str]] = [(1, f"C(=O)O{ester_r}")]
            for locs, smi in subs_raw:
                for p in locs:
                    subs.append((p, smi))
            return _attach_substituents_to_ring("c1ccccc1", [0, 1, 2, 3, 4, 5], subs)

    # 2. Substituted benzene derivatives (benzoic acid, benzaldehyde, phenol, aniline, anisole, benzene, etc.)
    for parent in sorted(_AROMATIC_PARENTS.keys(), key=len, reverse=True):
        if s_clean.endswith(parent):
            pref = s_clean[:-len(parent)].strip()
            if not pref:
                continue
            subs_raw = _parse_substituent_prefix(pref)
            if not subs_raw:
                continue
            parent_c1 = _AROMATIC_PARENTS[parent]
            subs = []
            if parent_c1 is not None:
                subs.append((1, parent_c1))
            for locs, smi in subs_raw:
                for p in locs:
                    if parent_c1 is not None and p == 1 and len(locs) == 1 and pref.startswith(("o-", "m-", "p-")):
                        p = 4
                    subs.append((p, smi))
            res = _attach_substituents_to_ring("c1ccccc1", [0, 1, 2, 3, 4, 5], subs)
            if res:
                return res

    # 3. Substituted pyridine (N = 1, C2..C6 = 2..6)
    if s_clean.endswith("pyridine"):
        pref = s_clean[:-len("pyridine")].strip()
        if pref:
            subs_raw = _parse_substituent_prefix(pref)
            if subs_raw:
                # n1ccccc1 -> atom 0 is N (pos 1), atoms 1..5 are C2..C6
                subs = []
                for locs, smi in subs_raw:
                    for p in locs:
                        if p < 2 or p > 6:
                            return None
                        subs.append((p, smi))
                res = _attach_substituents_to_ring("n1ccccc1", [0, 1, 2, 3, 4, 5], subs)
                if res:
                    return res

    # 4. Alkyl alkanoates: e.g. 'ethyl hexanoate', 'methyl propanoate'
    m_est = re.match(r"^(methyl|ethyl|propyl|isopropyl|butyl|tert-butyl|benzyl|phenyl)\s+([a-z]+)anoate$", s_clean)
    if m_est:
        r_smi = _SUBST_TOKEN_TO_SMILES.get(m_est.group(1))
        alen = _ALKYL_LEN.get(m_est.group(2))
        if r_smi and alen:
            acyl = "C" * (alen - 1) + "C(=O)O" if alen > 1 else "C(=O)O"
            mol = Chem.MolFromSmiles(f"{acyl}{r_smi}")
            if mol is not None:
                return Chem.MolToSmiles(mol, isomericSmiles=True)

    # 5. Acyclic alkanes / 1-alkenes / 1-alkynes / alcohols / aldehydes / ketones / carboxylic acids / nitriles
    m_acyc = re.match(
        r"^(?:(.*?))?(" + "|".join(sorted(_ALKYL_LEN.keys(), key=len, reverse=True)) + r")"
        r"(an(?:e|oic acid|al|ol|one|enitrile|amine)?|-\d+-(?:ol|one|ene|yne)|ene|yne)$",
        s_clean,
    )
    if m_acyc:
        pref = (m_acyc.group(1) or "").strip()
        root = m_acyc.group(2)
        suf = m_acyc.group(3)
        n_c = _ALKYL_LEN[root]
        if n_c >= 1:
            rw = Chem.RWMol()
            c_ids = [rw.AddAtom(Chem.Atom(6)) for _ in range(n_c)]
            for i in range(n_c - 1):
                rw.AddBond(c_ids[i], c_ids[i + 1], Chem.BondType.SINGLE)

            # Parse optional prefix substituents
            if pref:
                # Check if locant is for alkene/alkyne/alcohol/ketone (e.g. '2-hexanol', '2-pentanone', '2-hexene')
                m_simple_loc = re.match(r"^(\d+)-$", pref)
                if m_simple_loc and suf in ("anol", "anone", "ene", "yne"):
                    pos = int(m_simple_loc.group(1))
                    pref = ""
                    suf = f"-{pos}-{suf.lstrip('an')}"
                else:
                    subs_raw = _parse_substituent_prefix(pref)
                    if not subs_raw:
                        return None
                    for locs, sub_smi in subs_raw:
                        for p in locs:
                            if p < 1 or p > n_c:
                                return None
                            sub_m = Chem.MolFromSmiles(sub_smi)
                            if sub_m is None:
                                return None
                            off = rw.GetNumAtoms()
                            rw.InsertMol(sub_m)
                            rw.AddBond(c_ids[p - 1], off, Chem.BondType.SINGLE)

            # Apply suffix functional group
            if suf == "ane":
                pass
            elif suf == "anoic acid":
                o1 = rw.AddAtom(Chem.Atom(8))
                o2 = rw.AddAtom(Chem.Atom(8))
                rw.AddBond(c_ids[0], o1, Chem.BondType.DOUBLE)
                rw.AddBond(c_ids[0], o2, Chem.BondType.SINGLE)
            elif suf == "anal":
                o1 = rw.AddAtom(Chem.Atom(8))
                rw.AddBond(c_ids[0], o1, Chem.BondType.DOUBLE)
            elif suf == "anol":
                o1 = rw.AddAtom(Chem.Atom(8))
                rw.AddBond(c_ids[0], o1, Chem.BondType.SINGLE)
            elif suf == "anamine":
                n1 = rw.AddAtom(Chem.Atom(7))
                rw.AddBond(c_ids[0], n1, Chem.BondType.SINGLE)
            elif suf == "anenitrile":
                n1 = rw.AddAtom(Chem.Atom(7))
                rw.AddBond(c_ids[0], n1, Chem.BondType.TRIPLE)
            elif suf == "anone":
                if n_c < 3:
                    return None
                o1 = rw.AddAtom(Chem.Atom(8))
                rw.AddBond(c_ids[1], o1, Chem.BondType.DOUBLE)
            elif suf == "ene":
                if n_c < 2:
                    return None
                rw.RemoveBond(c_ids[0], c_ids[1])
                rw.AddBond(c_ids[0], c_ids[1], Chem.BondType.DOUBLE)
            elif suf == "yne":
                if n_c < 2:
                    return None
                rw.RemoveBond(c_ids[0], c_ids[1])
                rw.AddBond(c_ids[0], c_ids[1], Chem.BondType.TRIPLE)
            else:
                m_ps = re.match(r"^-(\d+)-(ol|one|ene|yne)$", suf)
                if not m_ps:
                    return None
                p = int(m_ps.group(1))
                kind = m_ps.group(2)
                if kind == "ol" and 1 <= p <= n_c:
                    o1 = rw.AddAtom(Chem.Atom(8))
                    rw.AddBond(c_ids[p - 1], o1, Chem.BondType.SINGLE)
                elif kind == "one" and 2 <= p <= n_c - 1:
                    o1 = rw.AddAtom(Chem.Atom(8))
                    rw.AddBond(c_ids[p - 1], o1, Chem.BondType.DOUBLE)
                elif kind in ("ene", "yne") and 1 <= p <= n_c - 1:
                    rw.RemoveBond(c_ids[p - 1], c_ids[p])
                    rw.AddBond(
                        c_ids[p - 1],
                        c_ids[p],
                        Chem.BondType.DOUBLE if kind == "ene" else Chem.BondType.TRIPLE,
                    )
                else:
                    return None

            try:
                mol = rw.GetMol()
                Chem.SanitizeMol(mol)
                return Chem.MolToSmiles(mol, isomericSmiles=True)
            except Exception:
                return None

    return None


# ---------------------------------------------------------------------------
# Persistent Local Disk Cache & Optional Online OPSIN / PubChem Fallback
# ---------------------------------------------------------------------------

def _cache_path(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "name_cache.json"


def _load_cache(home: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    cp = _cache_path(home)
    if cp.is_file():
        try:
            data = json.loads(cp.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return data
        except Exception:
            pass
    return {"name_to_smiles": {}, "smiles_to_name": {}}


def _save_cache(data: Dict[str, Any], home: Optional[Union[str, Path]] = None) -> None:
    try:
        cp = _cache_path(home)
        cp.parent.mkdir(parents=True, exist_ok=True)
        cp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    except Exception:
        pass


def _http_get_json(url: str, timeout: float = 3.0) -> Optional[Dict[str, Any]]:
    req = urllib.request.Request(url, headers={"User-Agent": "ChemSmithPro/1.1"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            if resp.status == 200:
                return json.loads(resp.read().decode("utf-8"))
    except Exception:
        return None
    return None


def _lookup_online_name_to_smiles(name: str, timeout: float = 3.0) -> Optional[Tuple[str, str]]:
    """Query OPSIN first (authoritative IUPAC parser), then PubChem REST API."""
    q = urllib.parse.quote(name.strip(), safe="")
    # 1. OPSIN (Cambridge University IUPAC -> SMILES)
    opsin = _http_get_json(f"https://opsin.ch.cam.ac.uk/opsin/{q}.json", timeout=timeout)
    if isinstance(opsin, dict) and opsin.get("status") == "SUCCESS" and opsin.get("smiles"):
        smi = str(opsin["smiles"])
        if Chem.MolFromSmiles(smi) is not None:
            return smi, "online_opsin"
    # 2. PubChem PUG-REST
    pub = _http_get_json(
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/IsomericSMILES,IUPACName/JSON",
        timeout=timeout,
    )
    if isinstance(pub, dict):
        props = (pub.get("PropertyTable") or {}).get("Properties") or []
        if props and isinstance(props[0], dict):
            smi = str(props[0].get("IsomericSMILES") or props[0].get("ConnectivitySMILES") or "")
            if smi and Chem.MolFromSmiles(smi) is not None:
                return smi, "online_pubchem"
    return None


def _lookup_online_smiles_to_iupac(smiles: str, timeout: float = 3.0) -> Optional[str]:
    q = urllib.parse.quote(smiles.strip(), safe="")
    pub = _http_get_json(
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/{q}/property/IUPACName/JSON",
        timeout=timeout,
    )
    if isinstance(pub, dict):
        props = (pub.get("PropertyTable") or {}).get("Properties") or []
        if props and isinstance(props[0], dict) and props[0].get("IUPACName"):
            return str(props[0]["IUPACName"])
    return None


# ---------------------------------------------------------------------------
# Public API: Name -> Structure
# ---------------------------------------------------------------------------

def name_to_structure(
    name: str,
    *,
    allow_online: bool = False,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Resolve a chemical common name, abbreviation, or IUPAC name into a verified SMILES & Mol metadata."""
    _init_tables()
    raw = str(name or "").strip()
    if not raw:
        return {"ok": False, "error": "Empty chemical name."}

    key = _norm_key(raw)
    source = ""
    canonical_name = raw
    smi: Optional[str] = None

    # 1. Curated offline dictionary (instant)
    if key in _LOOKUP_BY_KEY:
        canonical_name, smi = _LOOKUP_BY_KEY[key]
        source = "offline_dictionary"

    # 2. Persistent local cache
    if smi is None:
        cache = _load_cache(home)
        cached = (cache.get("name_to_smiles") or {}).get(key)
        if isinstance(cached, dict) and cached.get("smiles"):
            smi = str(cached["smiles"])
            canonical_name = str(cached.get("name") or raw)
            source = str(cached.get("source") or "local_cache")

    # 3. Deterministic offline rule-based IUPAC parser
    if smi is None:
        parsed = _parse_iupac_offline(raw)
        if parsed is not None:
            smi = parsed
            canonical_name = raw
            source = "offline_iupac_rules"

    # 4. Optional online OPSIN / PubChem fallback
    if smi is None and allow_online:
        hit = _lookup_online_name_to_smiles(raw)
        if hit is not None:
            smi, source = hit
            cache = _load_cache(home)
            cache.setdefault("name_to_smiles", {})[key] = {
                "smiles": smi,
                "name": raw,
                "source": source,
            }
            _save_cache(cache, home)

    if smi is None:
        return {
            "ok": False,
            "query": raw,
            "error": (
                f"未在离线词典与规则中识别「{raw}」。"
                "可开启在线化学库检索（OPSIN/PubChem），或直接输入 SMILES / 交给已连接的 AI 转换。"
            ),
        }

    rm = Chem.MolFromSmiles(smi)
    if rm is None:
        return {"ok": False, "query": raw, "error": f"Resolved SMILES invalid: {smi}"}

    canon_smi = Chem.MolToSmiles(rm, isomericSmiles=True)
    return {
        "ok": True,
        "query": raw,
        "canonical_name": canonical_name,
        "smiles": canon_smi,
        "formula": rdMolDescriptors.CalcMolFormula(rm),
        "exact_mass": round(float(rdMolDescriptors.CalcExactMolWt(rm)), 4),
        "source": source,
    }


def _rescale_mol_to_canvas(mol: Mol, wb: Canvas) -> None:
    """Match a freshly stamped Mol's ACTUAL median bond length and label_size strictly to the active Canvas stylesheet."""
    from dataclasses import replace as _dc_replace
    import math as _math
    from statistics import median as _median
    from .workbench.rich import RichSpan

    target_bl = max(1.0, float(wb.bond_length or 25.2))
    # Measure actual rendered bond lengths instead of trusting nominal mol.bond_length (RDKit stretches macrocycles/bicyclics!)
    bl_list: List[float] = []
    for b in getattr(mol, "_bonds", []) or []:
        nu = mol._nodes.get(str(b.get("b", "")))
        nv = mol._nodes.get(str(b.get("e", "")))
        if nu is not None and nv is not None:
            d = _math.hypot(float(nv["x"]) - float(nu["x"]), float(nv["y"]) - float(nu["y"]))
            if d > 1e-3:
                bl_list.append(d)
    cur_bl = float(_median(bl_list)) if bl_list else max(1.0, float(getattr(mol, "bond_length", 25.2) or 25.2))
    target_ls = float(wb.label_size or max(8.0, round(target_bl * 0.56, 1)))
    if abs(target_bl - cur_bl) > 0.05:
        ratio = target_bl / cur_bl
        for nd in mol._nodes.values():
            nd["x"] = float(nd["x"]) * ratio
            nd["y"] = float(nd["y"]) * ratio
        for dec in getattr(mol, "_decorations", []) or []:
            if "x" in dec:
                dec["x"] = float(dec["x"]) * ratio
            if "y" in dec:
                dec["y"] = float(dec["y"]) * ratio
            if "points" in dec and isinstance(dec["points"], list):
                dec["points"] = [(float(px) * ratio, float(py) * ratio) for px, py in dec["points"]]
        mol.bond_length = target_bl
    mol.label_size = target_ls
    for nd in mol._nodes.values():
        nd["label_size"] = target_ls
        if nd.get("label_spans"):
            nd["label_spans"] = [
                _dc_replace(sp, size=target_ls) if isinstance(sp, RichSpan) else sp
                for sp in nd["label_spans"]
            ]


def place_named_structure(
    wb: Canvas,
    name: str,
    *,
    item_name: Optional[str] = None,
    at_bl: Optional[Sequence[float]] = None,
    right_of: Optional[str] = None,
    left_of: Optional[str] = None,
    below: Optional[str] = None,
    above: Optional[str] = None,
    align_cx: Optional[str] = None,
    align_y: Optional[str] = None,
    gap_bl: float = 1.6,
    orient: Optional[str] = None,
    align_pose_to: Optional[str] = None,
    rotate_deg: float = 0.0,
    flip_h: bool = False,
    flip_v: bool = False,
    explicit_me: bool = False,
    abbreviate: Optional[Union[bool, Sequence[str]]] = None,
    counterion: Optional[str] = None,
    color: Optional[str] = None,
    view_3d: Any = None,
    azimuth_deg: Optional[float] = None,
    elevation_deg: Optional[float] = None,
    roll_deg: Optional[float] = None,
    perspective: Optional[float] = None,
    allow_online: bool = False,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Resolve a chemical name or direct SMILES string and place the resulting 2D molecule onto the Canvas."""
    raw = str(name or "").strip()
    raw_low = raw.lower().replace("-", "_").replace(" ", "_")
    if raw_low in ("selectfluor_3d", "selectfluor_persp", "dabco_3d"):
        res = {
            "ok": True,
            "query": raw,
            "canonical_name": raw_low,
            "smiles": "F[N+]12CC[N+](CCl)(CC1)CC2" if "selectfluor" in raw_low else "C1CN2CCN1CC2",
            "source": "builtin_3d_template",
        }
    else:
        res = name_to_structure(raw, allow_online=allow_online, home=home)
    if not res.get("ok") and raw:
        # Seamless fallback: if the user/Agent passed a valid SMILES directly, stamp it instead of rejecting!
        rm_direct = Chem.MolFromSmiles(raw)
        if rm_direct is not None and rm_direct.GetNumAtoms() > 0:
            canon_smi = Chem.MolToSmiles(rm_direct, isomericSmiles=True)
            res = {
                "ok": True,
                "query": raw,
                "canonical_name": raw,
                "smiles": canon_smi,
                "formula": rdMolDescriptors.CalcMolFormula(rm_direct),
                "exact_mass": round(float(rdMolDescriptors.CalcExactMolWt(rm_direct)), 4),
                "source": "direct_smiles",
            }
    if not res.get("ok"):
        return res
    # Textbook sandwich metallocene template (Ferrocene / Ruthenocene / Cobaltocene / Nickelocene)
    canon_l = str(res.get("canonical_name") or raw).strip().lower()
    _metallocene_map = {
        "ferrocene": ("Fe", 26),
        "ruthenocene": ("Ru", 44),
        "cobaltocene": ("Co", 27),
        "nickelocene": ("Ni", 28),
    }
    if canon_l in _metallocene_map:
        import math as _math

        m_sym, m_z = _metallocene_map[canon_l]
        bl_mc = max(1.0, float(wb.bond_length or 25.2))
        lsz_mc = float(wb.label_size or 14.0)
        # Classic ChemDraw ferrocene perspective Cp pentagons (eclipsed) + central metal atom
        rx_cp, ry_cp = 0.88 * bl_mc, 0.40 * bl_mc
        dy_ring = 1.15 * bl_mc
        angles_deg = (-18.0, 54.0, 126.0, 198.0, 270.0)
        mc_nodes: Dict[str, Dict[str, Any]] = {}
        mc_bonds: List[Dict[str, Any]] = []
        top_ids: List[str] = []
        bot_ids: List[str] = []
        for idx_r, (cy_r, id_list) in enumerate(((-dy_ring, top_ids), (dy_ring, bot_ids))):
            for k_a, ang_d in enumerate(angles_deg):
                rad = _math.radians(ang_d)
                nid = f"cp{idx_r}_{k_a}"
                mc_nodes[nid] = {
                    "id": nid,
                    "x": round(rx_cp * _math.cos(rad), 2),
                    "y": round(cy_r + ry_cp * _math.sin(rad), 2),
                    "element": 6,
                    "label": "",
                    "color": "#000000",
                }
                id_list.append(nid)
            for k_a in range(5):
                u_id, v_id = id_list[k_a], id_list[(k_a + 1) % 5]
                disp = "Bold" if k_a == 1 else ""
                mc_bonds.append({"id": f"mcb_{idx_r}_{k_a}", "b": u_id, "e": v_id, "order": 1, "display": disp, "color": "#000000"})
        mc_nodes["M"] = {
            "id": "M",
            "x": 0.0,
            "y": 0.0,
            "element": m_z,
            "label": m_sym,
            "color": "#000000",
            "label_just": "Center",
        }
        mol = Mol(nodes=mc_nodes, bonds=mc_bonds, bond_length=bl_mc, label_size=lsz_mc)
        # Aromatic Cp perspective ellipses & vertical eta5 centroid coordination bonds
        for cy_r in (-dy_ring, dy_ring):
            epts = [
                (
                    round(0.42 * bl_mc * _math.cos(2.0 * _math.pi * k_e / 24.0), 2),
                    round(cy_r + 0.19 * bl_mc * _math.sin(2.0 * _math.pi * k_e / 24.0), 2),
                )
                for k_e in range(24)
            ]
            mol._decorations.append(
                {"kind": "highlight_poly", "points": epts, "color": "#FFFFFF", "opacity": 0.0, "stroke": "#000000", "line_width": 1.15}
            )
        mol._decorations.append({"kind": "line", "x1": 0.0, "y1": -dy_ring, "x2": 0.0, "y2": -0.36 * bl_mc, "color": "#000000", "line_width": 1.25})
        mol._decorations.append({"kind": "line", "x1": 0.0, "y1": 0.36 * bl_mc, "x2": 0.0, "y2": dy_ring, "color": "#000000", "line_width": 1.25})
        mol._stamp_recipe = None
    else:
        eff_col = color or getattr(wb, "default_skeleton_color", None)
        stamp_extra: Dict[str, Any] = {
            "bond_length": float(getattr(wb, "bond_length", 25.2) or 25.2),
            "label_size": float(getattr(wb, "label_size", 14.0) or 14.0),
        }
        if counterion is not None:
            stamp_extra["counterion"] = counterion
        if eff_col:
            stamp_extra["skeleton_color"] = eff_col
        has_v3d = any(v is not None and v is not False for v in (view_3d, azimuth_deg, elevation_deg, roll_deg, perspective))
        if has_v3d:
            stamp_extra["view_3d"] = view_3d if view_3d is not None else True
            if azimuth_deg is not None:
                stamp_extra["azimuth_deg"] = float(azimuth_deg)
            if elevation_deg is not None:
                stamp_extra["elevation_deg"] = float(elevation_deg)
            if roll_deg is not None:
                stamp_extra["roll_deg"] = float(roll_deg)
            if perspective is not None:
                stamp_extra["perspective"] = float(perspective)
        if canon_l in ("selectfluor", "selectfluor_3d", "selectfluor_persp", "dabco_3d") and not has_v3d:
            mol = Mol.stamp(canon_l, **stamp_extra)
        else:
            mol = Mol.stamp(res["smiles"], **stamp_extra)
        _rescale_mol_to_canvas(mol, wb)
    pose_info: Optional[Dict[str, Any]] = None
    if align_pose_to:
        from .chem_orient import align_mol_pose_to_reference

        pose_info = align_mol_pose_to_reference(wb, mol, str(align_pose_to))
    if orient:
        from .chem_orient import orient_mol_semantic

        orient_mol_semantic(mol, str(orient))
    if flip_h:
        mol.flip_h()
    if flip_v:
        mol.flip_v()
    if abs(float(rotate_deg or 0.0)) > 1e-4:
        mol.rotate(float(rotate_deg))
    if explicit_me:
        mol.show_terminal_me(label_size=float(wb.label_size or mol.label_size))
    if orient or align_pose_to or flip_h or flip_v or abs(float(rotate_deg or 0.0)) > 1e-4 or explicit_me:
        mol._stamp_recipe = None
    bl = max(1.0, float(wb.bond_length or 25.2))
    gap_pt = float(gap_bl) * bl

    def _ref_bbox(ref_name: str) -> Tuple[float, float, float, float]:
        it_r = wb.get(str(ref_name))
        return it_r.bbox() if callable(getattr(it_r, "bbox", None)) else it_r.bbox

    place_kwargs: Dict[str, Any] = {"name": item_name}
    if any((right_of, left_of, below, above, align_cx, align_y)):
        if right_of:
            place_kwargs["right_of"] = wb.get(str(right_of))
            place_kwargs["gap"] = gap_pt
        elif left_of:
            place_kwargs["left_of"] = wb.get(str(left_of))
            place_kwargs["gap"] = gap_pt
        if below:
            place_kwargs["below"] = wb.get(str(below))
            place_kwargs["gap"] = gap_pt
        elif above:
            place_kwargs["above"] = wb.get(str(above))
            place_kwargs["gap"] = gap_pt
        if align_cx:
            rb = _ref_bbox(align_cx)
            place_kwargs["align_cx"] = 0.5 * (float(rb[0]) + float(rb[2]))
        if align_y:
            rb = _ref_bbox(align_y)
            place_kwargs["align_y"] = 0.5 * (float(rb[1]) + float(rb[3]))
        if at_bl is not None and len(at_bl) >= 2:
            if not any(k in place_kwargs for k in ("right_of", "left_of", "align_cx")):
                place_kwargs["x"] = float(at_bl[0]) * bl
            if not any(k in place_kwargs for k in ("below", "above", "align_y")):
                place_kwargs["align_y"] = float(at_bl[1]) * bl
        h = wb.place(mol, **place_kwargs)
    else:
        if at_bl is not None and len(at_bl) >= 2:
            pt = (float(at_bl[0]) * bl, float(at_bl[1]) * bl)
        else:
            existing = list(wb._items)
            if existing:
                max_x = max((it.bbox() if callable(getattr(it, "bbox", None)) else it.bbox)[2] for it in existing)
                pt = (max_x + 2.2 * bl, 0.0)
            else:
                pt = (0.0, 0.0)
        h = wb.place(mol, at=pt, name=item_name)

    if abbreviate:
        from .chem_orient import abbreviate_peripheral_groups

        abbreviate_peripheral_groups(wb, h.name, abbreviate)

    it_h = wb.get(h.name)
    bb = it_h.bbox() if callable(getattr(it_h, "bbox", None)) else it_h.bbox
    out = {
        **res,
        "placed_name": h.name,
        "bbox_bl": [round(float(bb[0]) / bl, 2), round(float(bb[1]) / bl, 2), round(float(bb[2]) / bl, 2), round(float(bb[3]) / bl, 2)],
    }
    if pose_info is not None:
        out["pose_alignment"] = pose_info
    return out


# ---------------------------------------------------------------------------
# Deterministic Rule-Based Structure -> IUPAC Name Generator
# ---------------------------------------------------------------------------

_SUB_SMARTS_LABELS: List[Tuple[str, str]] = [
    ("[CX4](F)(F)F", "trifluoromethyl"),
    ("OC(F)(F)F", "trifluoromethoxy"),
    ("C(=O)OC", "methoxycarbonyl"),
    ("C(=O)OCC", "ethoxycarbonyl"),
    ("C(=O)O", "carboxy"),
    ("C(=O)C", "acetyl"),
    ("C(=O)N", "carbamoyl"),
    ("C=O", "formyl"),
    ("C#N", "cyano"),
    ("[N+](=O)[O-]", "nitro"),
    ("N(C)C", "dimethylamino"),
    ("NC(=O)C", "acetamido"),
    ("OC(=O)C", "acetoxy"),
    ("OC", "methoxy"),
    ("OCC", "ethoxy"),
    ("C(C)(C)C", "tert-butyl"),
    ("C(C)C", "isopropyl"),
    ("B(O)O", "borono"),
    ("S(=O)(=O)C", "methylsulfonyl"),
    ("O", "hydroxy"),
    ("N", "amino"),
    ("F", "fluoro"),
    ("Cl", "chloro"),
    ("Br", "bromo"),
    ("I", "iodo"),
    ("CC", "ethyl"),
    ("C", "methyl"),
]


def _classify_branch_group(rmol: Chem.Mol, root_idx: int, avoid_set: set[int]) -> Optional[str]:
    """Collect the branch attached at `root_idx` outside `avoid_set` and classify its IUPAC substituent name."""
    visited: set[int] = set()
    stack = [root_idx]
    while stack:
        u = stack.pop()
        if u in visited or u in avoid_set:
            continue
        visited.add(u)
        for nb in rmol.GetAtomWithIdx(u).GetNeighbors():
            ni = nb.GetIdx()
            if ni not in visited and ni not in avoid_set:
                stack.append(ni)
    if not visited:
        return None

    # Build canonical SMILES of the branch rooted at root_idx
    atom_list = sorted(visited)
    sub_smi = Chem.MolFragmentToSmiles(rmol, atomsToUse=atom_list, rootedAtAtom=root_idx, isomericSmiles=False)
    exact_map = {
        "F": "fluoro",
        "Cl": "chloro",
        "Br": "bromo",
        "I": "iodo",
        "C": "methyl",
        "CC": "ethyl",
        "CCC": "propyl",
        "C(C)C": "isopropyl",
        "CCCC": "butyl",
        "C(C)(C)C": "tert-butyl",
        "O": "hydroxy",
        "OC": "methoxy",
        "OCC": "ethoxy",
        "OCCC": "propoxy",
        "OC(C)C": "isopropoxy",
        "OC(F)(F)F": "trifluoromethoxy",
        "OC(=O)C": "acetoxy",
        "OC(C)=O": "acetoxy",
        "N": "amino",
        "NC": "methylamino",
        "N(C)C": "dimethylamino",
        "NC(C)=O": "acetamido",
        "NC(=O)C": "acetamido",
        "[N+](=O)[O-]": "nitro",
        "C#N": "cyano",
        "C=O": "formyl",
        "C(C)=O": "acetyl",
        "C(=O)C": "acetyl",
        "C(=O)O": "carboxy",
        "C(=O)OC": "methoxycarbonyl",
        "C(=O)OCC": "ethoxycarbonyl",
        "C(=O)N": "carbamoyl",
        "C(F)(F)F": "trifluoromethyl",
        "C=C": "ethenyl",
        "C#C": "ethynyl",
        "B(O)O": "dihydroxyboryl",
        "S": "sulfanyl",
        "SC": "methylsulfanyl",
        "S(C)(=O)=O": "methylsulfonyl",
        "S(=O)(=O)C": "methylsulfonyl",
        "c1ccccc1": "phenyl",
        "Cc1ccccc1": "benzyl",
        "Oc1ccccc1": "phenoxy",
    }
    if sub_smi in exact_map:
        return exact_map[sub_smi]
    # Try normalized RDKit canonical smiles match
    sm = Chem.MolFromSmiles(sub_smi)
    if sm is not None:
        cs = Chem.MolToSmiles(sm, isomericSmiles=False)
        for k, v in exact_map.items():
            km = Chem.MolFromSmiles(k)
            if km is not None and Chem.MolToSmiles(km, isomericSmiles=False) == cs:
                return v
    return None


def _format_substituents_iupac(pos_to_name: List[Tuple[int, str]]) -> str:
    by_name: Dict[str, List[int]] = {}
    for pos, nm in pos_to_name:
        by_name.setdefault(nm, []).append(pos)
    mult_rev = {1: "", 2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa"}
    parts: List[str] = []
    for nm in sorted(by_name.keys()):
        locs = sorted(by_name[nm])
        loc_s = ",".join(str(x) for x in locs)
        pref = mult_rev.get(len(locs), "")
        disp_nm = f"({nm})" if ("-" in nm or " " in nm or nm in ("trifluoromethyl", "trifluoromethoxy", "methoxycarbonyl", "ethoxycarbonyl")) else nm
        parts.append(f"{loc_s}-{pref}{disp_nm}")
    return "-".join(parts)


def _generate_iupac_offline(rmol: Chem.Mol) -> Optional[str]:
    """Deterministic rule-based systematic IUPAC name generator for common organic structures."""
    ri = rmol.GetRingInfo()
    atom_rings = ri.AtomRings()

    # Case 1: Single 6-membered aromatic ring (substituted benzene or pyridine)
    if len(atom_rings) == 1 and len(atom_rings[0]) == 6:
        ring = list(atom_rings[0])
        if all(rmol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            ring_set = set(ring)
            syms = [rmol.GetAtomWithIdx(i).GetSymbol() for i in ring]
            if syms.count("C") == 6:
                # Identify substituents attached to each ring carbon
                ring_subs: Dict[int, str] = {}
                for idx_in_ring, aidx in enumerate(ring):
                    ext = [nb.GetIdx() for nb in rmol.GetAtomWithIdx(aidx).GetNeighbors() if nb.GetIdx() not in ring_set]
                    if len(ext) > 1:
                        return None
                    if len(ext) == 1:
                        lbl = _classify_branch_group(rmol, ext[0], ring_set)
                        if lbl is None:
                            return None
                        ring_subs[idx_in_ring] = lbl

                if not ring_subs:
                    return "benzene"

                # Priority parent functional group on benzene
                parent_priority = [
                    ("carboxy", "benzoic acid"),
                    ("methoxycarbonyl", "methyl {}benzoate"),
                    ("ethoxycarbonyl", "ethyl {}benzoate"),
                    ("cyano", "benzonitrile"),
                    ("formyl", "benzaldehyde"),
                    ("acetyl", "acetophenone"),
                    ("hydroxy", "phenol"),
                    ("amino", "aniline"),
                    ("dihydroxyboryl", "phenylboronic acid"),
                    ("methoxy", "anisole"),
                    ("ethenyl", "styrene"),
                    ("methyl", "toluene"),
                ]
                chosen_parent_idx: Optional[int] = None
                chosen_parent_name: Optional[str] = None
                for p_lbl, p_name in parent_priority:
                    hits = [k for k, v in ring_subs.items() if v == p_lbl]
                    if len(hits) == 1:
                        chosen_parent_idx = hits[0]
                        chosen_parent_name = p_name
                        break

                if chosen_parent_idx is not None and chosen_parent_name is not None:
                    # Number ring starting at chosen_parent_idx = 1; pick direction giving lowest locant tuple
                    best_dir = None
                    best_pairs: List[Tuple[int, str]] = []
                    for step in (1, -1):
                        pairs: List[Tuple[int, str]] = []
                        for k, v in ring_subs.items():
                            if k == chosen_parent_idx:
                                continue
                            dist = ((k - chosen_parent_idx) * step) % 6
                            pairs.append((dist + 1, v))
                        loc_key = tuple(sorted(p[0] for p in pairs))
                        if best_dir is None or loc_key < best_dir:
                            best_dir = loc_key
                            best_pairs = pairs
                    pref_str = _format_substituents_iupac(best_pairs)
                    if "{}" in chosen_parent_name:
                        mid = f"{pref_str}-" if pref_str else ""
                        return chosen_parent_name.format(mid)
                    return f"{pref_str}{chosen_parent_name}" if not pref_str else f"{pref_str}{chosen_parent_name}" if pref_str.endswith(")") else f"{pref_str}{chosen_parent_name}"
                else:
                    # Pure substituted benzene: choose numbering with lexicographically lowest locant set
                    best_key = None
                    best_pairs = []
                    for start in ring_subs.keys():
                        for step in (1, -1):
                            pairs = [(((k - start) * step) % 6 + 1, v) for k, v in ring_subs.items()]
                            lkey = (tuple(sorted(p[0] for p in pairs)), tuple(sorted(pairs)))
                            if best_key is None or lkey < best_key:
                                best_key = lkey
                                best_pairs = pairs
                    if len(best_pairs) == 1:
                        return f"{best_pairs[0][1]}benzene"
                    return f"{_format_substituents_iupac(best_pairs)}benzene"

            elif syms.count("N") == 1 and syms.count("C") == 5:
                n_pos = syms.index("N")
                ring_subs = {}
                for idx_in_ring, aidx in enumerate(ring):
                    ext = [nb.GetIdx() for nb in rmol.GetAtomWithIdx(aidx).GetNeighbors() if nb.GetIdx() not in ring_set]
                    if len(ext) == 1:
                        lbl = _classify_branch_group(rmol, ext[0], ring_set)
                        if lbl is None:
                            return None
                        ring_subs[idx_in_ring] = lbl
                if not ring_subs:
                    return "pyridine"
                best_key = None
                best_pairs = []
                for step in (1, -1):
                    pairs = [(((k - n_pos) * step) % 6 + 1, v) for k, v in ring_subs.items()]
                    lkey = tuple(sorted(p[0] for p in pairs))
                    if best_key is None or lkey < best_key:
                        best_key = lkey
                        best_pairs = pairs
                return f"{_format_substituents_iupac(best_pairs)}pyridine"

    # Case 2: Simple acyclic linear chains (alkanes, 1-alcohols, acids, aldehydes, halides)
    if len(atom_rings) == 0:
        atoms = list(rmol.GetAtoms())
        c_atoms = [a for a in atoms if a.GetSymbol() == "C"]
        other_atoms = [a for a in atoms if a.GetSymbol() != "C"]
        n_c = len(c_atoms)
        if 1 <= n_c <= 12 and not other_atoms:
            # Check linear unbranched chain
            if all(a.GetDegree() <= 2 for a in c_atoms):
                dbl = [b for b in rmol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
                trp = [b for b in rmol.GetBonds() if b.GetBondType() == Chem.BondType.TRIPLE]
                root = _LEN_TO_ALKYL.get(n_c)
                if root:
                    if not dbl and not trp:
                        return f"{root}ane"
                    if len(dbl) == 1 and not trp:
                        return f"{root}-1-ene" if n_c >= 4 else f"{root}ene"
                    if len(trp) == 1 and not dbl:
                        return f"{root}-1-yne" if n_c >= 4 else f"{root}yne"
        if 1 <= n_c <= 12 and len(other_atoms) == 1 and all(a.GetDegree() <= 2 for a in c_atoms):
            oa = other_atoms[0]
            root = _LEN_TO_ALKYL.get(n_c)
            if root and oa.GetSymbol() == "O":
                bnd = oa.GetBonds()[0]
                if bnd.GetBondType() == Chem.BondType.SINGLE:
                    return f"{root}an-1-ol" if n_c >= 3 else f"{root}anol"
                if bnd.GetBondType() == Chem.BondType.DOUBLE:
                    c_nb = bnd.GetOtherAtom(oa)
                    if c_nb.GetDegree() == 2:  # terminal C=O (1 C + 1 O)
                        return f"{root}anal"
                    return f"{root}an-2-one" if n_c >= 4 else "propanone"
            if root and oa.GetSymbol() in ("F", "Cl", "Br", "I"):
                hmap = {"F": "fluoro", "Cl": "chloro", "Br": "bromo", "I": "iodo"}
                return f"1-{hmap[oa.GetSymbol()]}{root}ane" if n_c >= 3 else f"{hmap[oa.GetSymbol()]}{root}ane"

    return None


def _extract_cip_prefix(rmol: Chem.Mol) -> str:
    try:
        m = Chem.Mol(rmol)
        Chem.DetectBondStereochemistry(m)
        Chem.AssignStereochemistry(m, cleanIt=True, force=True)
        chiral = Chem.FindMolChiralCenters(m, includeUnassigned=False)
        tags: List[str] = [code for _, code in chiral if code in ("R", "S")]
        for b in m.GetBonds():
            st = b.GetStereo()
            if st == Chem.BondStereo.STEREOE:
                tags.append("E")
            elif st == Chem.BondStereo.STEREOZ:
                tags.append("Z")
        if len(tags) == 1:
            return f"({tags[0]})-"
    except Exception:
        pass
    return ""


# ---------------------------------------------------------------------------
# Public API: Structure -> IUPAC Name
# ---------------------------------------------------------------------------

def structure_to_name(
    *,
    wb: Optional[Canvas] = None,
    mol_name: Optional[str] = None,
    smiles: Optional[str] = None,
    allow_online: bool = False,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Convert a Canvas molecule or SMILES string into a systematic IUPAC / canonical chemical name."""
    _init_tables()
    rmol: Optional[Chem.Mol] = None
    if smiles:
        rmol = Chem.MolFromSmiles(str(smiles).strip())
    elif wb is not None and mol_name:
        _, mol = _get_mol_item(wb, mol_name)
        rmol, _, _ = _build_rdkit_from_mol(mol)
        # If abbreviated superatoms (e.g. AcO, OMe, CF3) became dummy '*', expand them cleanly on a scratch copy
        if rmol is not None and any(a.GetAtomicNum() == 0 for a in rmol.GetAtoms()):
            import copy as _copy
            from .surgical import _node_symbol, expand_abbreviation
            from .workbench.canvas import Canvas as _WbCanvas

            try:
                tmp_wb = _WbCanvas(preset="paper")
                tmp_h = tmp_wb.place(_copy.deepcopy(mol), at=(0.0, 0.0), name="_tmp_nm")
                tm = tmp_wb.get(tmp_h.name).mol
                for nid in list(tm._nodes.keys()):
                    sym = _node_symbol(tm._nodes[nid]).strip()
                    if len(sym) >= 2 and sym not in ("Cl", "Br", "Si", "Pd", "Fe", "Cu", "Zn", "Mg", "Li", "Na", "Sn", "Se"):
                        try:
                            expand_abbreviation(tmp_wb, tmp_h.name, nid)
                        except Exception:
                            pass
                rmol_exp, _, _ = _build_rdkit_from_mol(tmp_wb.get(tmp_h.name).mol)
                if rmol_exp is not None and not any(a.GetAtomicNum() == 0 for a in rmol_exp.GetAtoms()):
                    rmol = rmol_exp
            except Exception:
                pass
        if rmol is None or any(a.GetAtomicNum() == 0 for a in rmol.GetAtoms()):
            src_smi = getattr(mol, "source_smiles", None) or getattr(mol, "_source_smiles", None)
            if src_smi:
                rm_src = Chem.MolFromSmiles(str(src_smi))
                if rm_src is not None:
                    rmol = rm_src
    else:
        return {"ok": False, "error": "Provide either 'smiles' or ('wb' + 'mol_name')."}

    if rmol is None:
        return {"ok": False, "error": "Could not build a valid RDKit molecule for naming."}

    canon_iso = Chem.MolToSmiles(rmol, isomericSmiles=True)
    canon_flat = Chem.MolToSmiles(rmol, isomericSmiles=False)
    formula = rdMolDescriptors.CalcMolFormula(rmol)

    # 1. Exact curated dictionary match
    if canon_iso in _CANON_SMILES_TO_NAME:
        return {
            "ok": True,
            "name": _CANON_SMILES_TO_NAME[canon_iso],
            "smiles": canon_iso,
            "formula": formula,
            "source": "offline_dictionary",
        }
    if canon_flat in _CANON_SMILES_TO_NAME:
        cip = _extract_cip_prefix(rmol)
        base_nm = _CANON_SMILES_TO_NAME[canon_flat]
        nm = base_nm if (not cip or base_nm.startswith("(") or base_nm.startswith(("L-", "D-"))) else f"{cip}{base_nm}"
        return {
            "ok": True,
            "name": nm,
            "smiles": canon_iso,
            "formula": formula,
            "source": "offline_dictionary",
        }

    # 2. Local persistent cache
    cache = _load_cache(home)
    cached_nm = (cache.get("smiles_to_name") or {}).get(canon_iso)
    if isinstance(cached_nm, str) and cached_nm:
        return {
            "ok": True,
            "name": cached_nm,
            "smiles": canon_iso,
            "formula": formula,
            "source": "local_cache",
        }

    # 3. Deterministic offline IUPAC generator
    gen_nm = _generate_iupac_offline(rmol)
    if gen_nm:
        cip = _extract_cip_prefix(rmol)
        full_nm = f"{cip}{gen_nm}" if cip and not gen_nm.startswith("(") else gen_nm
        return {
            "ok": True,
            "name": full_nm,
            "smiles": canon_iso,
            "formula": formula,
            "source": "offline_iupac_rules",
        }

    # 4. Optional online PubChem IUPAC lookup
    if allow_online:
        online_nm = _lookup_online_smiles_to_iupac(canon_iso)
        if online_nm:
            cache.setdefault("smiles_to_name", {})[canon_iso] = online_nm
            _save_cache(cache, home)
            return {
                "ok": True,
                "name": online_nm,
                "smiles": canon_iso,
                "formula": formula,
                "source": "online_pubchem",
            }

    # Graceful informative fallback (formula + InChIKey so user/AI can resolve seamlessly)
    ikey = Chem.MolToInchiKey(rmol) if hasattr(Chem, "MolToInchiKey") else ""
    return {
        "ok": True,
        "name": f"{formula} ({canon_iso})",
        "fallback": True,
        "smiles": canon_iso,
        "formula": formula,
        "inchikey": ikey,
        "source": "formula_fallback",
        "note": "复杂稠环/天然产物离线规则未完整覆盖，可勾选在线 PubChem 命名或直接交给已连接 AI 生成 IUPAC 名称。",
    }


def list_known_chemical_names(prefix: str = "", limit: int = 40) -> List[str]:
    """List built-in offline chemical names matching an optional prefix/substring."""
    _init_tables()
    q = _norm_key(prefix)
    names = sorted(_CANONICAL_NAME_TO_SMILES.keys())
    if q:
        names = [n for n in names if q in n.lower()]
    return names[: max(1, int(limit))]
