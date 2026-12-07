#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Supported Species Module

This module provides functionality for managing and displaying supported organisms
in the PySeqRNA package.

Features:
    - Predefined registry mapping organism codes to scientific/cultivar names
    - Validation of command line species options for full or limited analysis
    - Grid-formatted tabular console display of all supported species
    - Code existence checks and name retrieval queries

Classes:
    - SupportedSpecies: Handles the supported organisms information and display

:Created: May 20, 2021
:Updated: January 22, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional
import json
import logging
import re
import sys
import tempfile


class SupportedSpecies:
    """
    A class to manage supported species information and display.

    This class provides functionality to:
    - Store and manage supported organism information
    - Display supported organisms in a formatted table
    - Validate organism codes
    - Get organism information
    - Validate command line options for species

    Attributes:
        organisms (Dict[str, str]): Dictionary mapping organism codes to species names
    """

    def __init__(self, logger=None):
        """
        Initialize the SupportedSpecies class with predefined organisms.

        Args:
            logger: Logger instance for recording operations. If None, creates a new logger.
        """
        self.organisms = organisms
        self.logger = logger or logging.getLogger(__name__)

    def validate_options(self, options) -> bool:
        """
        Validate the provided command line options for species selection.

        Args:
            options: Command line options containing species information

        Returns:
            bool: True if species is valid for full analysis, False if limited analysis possible

        Raises:
            SystemExit: If no species is provided
        """
        if not hasattr(options, "species") or options.species is None:
            self.logger.error("Please provide a species and organism type")
            sys.exit(1)

        info = self.resolve_species(
            options.species,
            organism_type=getattr(options, "organism_type", None),
            taxid=getattr(options, "taxid", None),
            kegg_code=getattr(options, "kegg_species", None),
            allow_network=False,
        )
        if info.ensembl_code in self.organisms:
            self.logger.info(
                f"Using species: {self.organisms[info.ensembl_code]} "
                f"(division={info.division}, kegg={info.kegg_code or 'auto'}, taxid={info.taxid or 'auto'})"
            )
            return True

        if info.kegg_code or info.taxid:
            self.logger.info(
                f"Using resolved species '{options.species}' "
                f"(division={info.division}, kegg={info.kegg_code or 'N/A'}, taxid={info.taxid or 'N/A'})"
            )
            return True

        self.logger.warning(f"Species '{options.species}' not found in built-in supported organisms")
        self.logger.info("Custom GMT/GAF or online KEGG/NCBI lookup will be attempted if functional annotation is enabled.")
        return False

    def display_organisms(self) -> None:
        """
        Display supported organisms in a formatted table.

        The table shows species names, codes, division, KEGG code, and TaxID.
        """
        table = []
        for code, desc in self.organisms.items():
            info = resolve_species_info(code, allow_network=False)
            table.append([desc.strip(), code, info.division, info.kegg_code or "-", info.taxid or "-"])
        print("\nSupported Organisms:")
        try:
            from tabulate import tabulate  # type: ignore[import-untyped]

            print(
                tabulate(
                    table,
                    headers=["Species Name", "Species Code", "Division", "KEGG", "TaxID"],
                    tablefmt="grid",
                )
            )
        except ImportError:
            print(" | ".join(["Species Name", "Species Code", "Division", "KEGG", "TaxID"]))
            for row in table:
                print(" | ".join(str(v) for v in row))
        print()
        sys.exit()

    def is_supported(self, organism_code: str) -> bool:
        """
        Check if an organism code (Ensembl code, KEGG code, or TaxID) is supported.
        """
        if organism_code in self.organisms:
            return True
        key = str(organism_code or "").strip().lower()
        return key in _KEGG_TO_ENSEMBL or key in _TAXID_TO_ENSEMBL

    def resolve_species(
        self,
        species: str,
        organism_type: Optional[str] = None,
        taxid: Optional[str] = None,
        kegg_code: Optional[str] = None,
        allow_network: bool = True,
        cache_dir: Optional[str] = None,
    ) -> "SpeciesMetadata":
        """Resolve an Ensembl code, KEGG organism code, TaxID, or scientific name."""
        return resolve_species_info(
            species=species,
            organism_type=organism_type,
            taxid=taxid,
            kegg_code=kegg_code,
            allow_network=allow_network,
            cache_dir=cache_dir,
        )

    def get_species_name(self, organism_code: str) -> str:
        """
        Get the species name for a given organism code.

        Args:
            organism_code (str): The organism code

        Returns:
            str: The species name

        Raises:
            ValueError: If the organism code is not supported
        """
        if not self.is_supported(organism_code):
            raise ValueError(f"Unsupported organism code: {organism_code}")
        return self.organisms[organism_code]

    def get_all_organisms(self) -> Dict[str, str]:
        """
        Get all supported organisms.

        Returns:
            Dict[str, str]: Dictionary of organism codes and species names
        """
        return self.organisms.copy()

    def get_organism_codes(self) -> List[str]:
        """
        Get list of supported organism codes.

        Returns:
            List[str]: List of supported organism codes
        """
        return list(self.organisms.keys())

    def get_species_names(self) -> List[str]:
        """
        Get list of supported species names.

        Returns:
            List[str]: List of supported species names
        """
        return list(self.organisms.values())


organisms = {
    "tajulius": "Triticum aestivum Julius genes (PGSBv2.0_Julius)",
    "sitalica": "Setaria italica genes (Setaria_italica_v2.0)",
    "tccriollo": "Theobroma cacao Belizian Criollo B97-61/B2 genes (Criollo_cocoa_genome_V2)",
    "clanatus": "Citrullus lanatus genes (Cla97_v1)",
    "lsativa": "Lactuca sativa genes (Lsat_Salinas_v7)",
    "brro18": "Brassica rapa R-o-18 genes (SCU_BraROA_2.3)",
    "cmelo": "Cucumis melo genes (Melonv4)",
    "oindica": "Oryza sativa Indica Group genes (ASM465v1)",
    "mpolymorpha": "Marchantia polymorpha genes (Marchanta_polymorpha_v1)",
    "tdicoccoides": "Triticum dicoccoides genes (WEWSeq v.1.0)",
    "ccanephora": "Coffea canephora genes (AUK_PRJEB4211_v1)",
    "stuberosum": "Solanum tuberosum genes (SolTub_3.0)",
    "oeuropaea": "Olea europaea genes (OLEA9)",
    "hannuus": "Helianthus annuus genes (HanXRQr2.0-SUNRISE)",
    "tturgidum": "Triticum turgidum genes (svevo)",
    "pvulgaris": "Phaseolus vulgaris genes (PhaVulg1_0)",
    "bvulgaris": "Beta vulgaris genes (RefBeet-1.2.2)",
    "creinhardtii": "Chlamydomonas reinhardtii genes (Chlamydomonas_reinhardtii_v5.5)",
    "esalsugineum": "Eutrema salsugineum genes (Eutsalg1_0)",
    "mtruncatula": "Medicago truncatula genes (MedtrA17_4.0)",
    "ppatens": "Physcomitrium patens genes (Phypa V3)",
    "vvinifera": "Vitis vinifera genes (PN40024.v4)",
    "slycopersicum": "Solanum lycopersicum genes (SL3.0)",
    "pvera": "Pistacia vera genes (PisVer_v2)",
    "mesculenta": "Manihot esculenta genes (Manihot esculenta v6)",
    "ptrichocarpa": "Populus trichocarpa genes (Pop_tri_v3)",
    "fcarica": "Ficus carica genes (UNIPI_FiCari_1.0)",
    "graimondii": "Gossypium raimondii genes (Graimondii2_0_v6)",
    "phallii": "Panicum hallii HAL2 genes (PhalliiHAL_v2.1)",
    "onivara": "Oryza nivara genes (Oryza_nivara_v1.0)",
    "qlobata": "Quercus lobata genes (ValleyOak3.0)",
    "ccardunculus": "Cynara cardunculus genes (CcrdV1)",
    "nattenuata": "Nicotiana attenuata genes (NIATTr2)",
    "tamace": "Triticum aestivum Mace genes (PGSBv2.0_Mace)",
    "psomniferum": "Papaver somniferum genes (ASM357369v1)",
    "scereale": "Secale cereale genes (Rye_Lo7_2018_v1p1p1)",
    "bdistachyon": "Brachypodium distachyon genes (Brachypodium_distachyon_v3.0)",
    "smoellendorffii": "Selaginella moellendorffii genes (v1.0)",
    "sindicum": "Sesamum indicum genes (S_indicum_v1.0)",
    "opunctata": "Oryza punctata genes (Oryza_punctata_v1.2)",
    "rchinensis": "Rosa chinensis genes (RchiOBHm-V2)",
    "turartu": "Triticum urartu genes (Tu2.0)",
    "csfemale": "Cannabis sativa female genes (cs10)",
    "cbraunii": "Chara braunii genes (Cbr_1.0)",
    "sviridis": "Setaria viridis genes (Setaria_viridis_v2.0)",
    "hvgoldenpromise": "Hordeum vulgare GoldenPromise genes (GPv1)",
    "gmax": "Glycine max genes (Glycine_max_v2.1)",
    "hvulgare": "Hordeum vulgare genes (MorexV3_pseudomolecules_assembly)",
    "ccitriodora": "Corymbia citriodora genes (Ccitriodora_v2_1)",
    "tarobigus": "Triticum aestivum Robigus genes (TGAC_robigus)",
    "itriloba": "Ipomoea triloba genes (ASM357664v1)",
    "taarinalrfor": "Triticum aestivum Arinalrfor genes (PGSBv2.0_Arinalrfor)",
    "hvtritex": "Hordeum vulgare TRITEX genes (Morex_V2_scaf)",
    "tanorin61": "Triticum aestivum Norin61 genes (PGSBv2.0_Norin61)",
    "tamattis": "Triticum aestivum Sy Mattis genes (PGSBv2.0_Mattis)",
    "achinensis": "Actinidia chinensis genes (Red5_PS1_1.69.0)",
    "oesylvestris": "Olea europaea var. sylvestris genes (O_europaea_v1)",
    "egrandis": "Eucalyptus grandis genes (Egrandis1_0)",
    "tacadenza": "Triticum aestivum Cadenza genes (TGAC_cadenza)",
    "aofficinalis": "Asparagus officinalis genes (Aspof.V1)",
    "taestivum": "Triticum aestivum genes (IWGSC)",
    "csativa": "Camelina sativa genes (Cs)",
    "langustifolius": "Lupinus angustifolius genes (LupAngTanjil_v1.0)",
    "pavium": "Prunus avium genes (PAV_r1.0)",
    "ahalleri": "Arabidopsis halleri genes (Ahal2.2)",
    "phfil2": "Panicum hallii FIL2 genes (PHallii_v3.1)",
    "ncolorata": "Nymphaea colorata genes (ASM883128v1)",
    "psativum": "Pisum sativum genes (Pisum_sativum_v1a)",
    "tcacao": "Theobroma cacao Matina 1-6 genes (Theobroma_cacao_20110822)",
    "aalpina": "Arabis alpina genes (A_alpina_V4)",
    "oglumipatula": "Oryza glumipatula genes (Oryza_glumaepatula_v1.5)",
    "oglaberrima": "Oryza glaberrima genes (Oryza_glaberrima_V1)",
    "cmerolae": "Cyanidioschyzon merolae genes (ASM9120v1)",
    "taclaire": "Triticum aestivum Claire genes (TGAC_paragon)",
    "ccrispus": "Chondrus crispus genes (ASM35022v2)",
    "tpratense": "Trifolium pratense genes (Trpr)",
    "cclementina": "Citrus clementina genes (Citrus_clementina_v1.0)",
    "jregia": "Juglans regia genes (Walnut_2.0)",
    "talandmark": "Triticum aestivum Landmark genes (PGSBv2.0_Landmark)",
    "sspontaneum": "Saccharum spontaneum genes (Sspon.HiC_chr_asm)",
    "ppersica": "Prunus persica genes (Prunus_persica_NCBIv2)",
    "drotundata": "Dioscorea rotundata genes (TDr96_F1_v2_PseudoChromosome)",
    "zmays": "Zea mays genes (Zm-B73-REFERENCE-NAM-5.0)",
    "cquinoa": "Chenopodium quinoa genes (ASM168347v1)",
    "sbicolor": "Sorghum bicolor genes (Sorghum_bicolor_NCBIv3)",
    "tspelta": "Triticum spelta genes (PGSBv2.0_Spelta)",
    "ecurvula": "Eragrostis curvula genes (CERZOS_E.curvula1.0)",
    "cannuum": "Capsicum annuum genes (ASM51225v2)",
    "etef": "Eragrostis tef genes (ASM97063v1)",
    "kfedtschenkoi": "Kalanchoe fedtschenkoi genes (K_fedtschenkoi_M2_v1)",
    "obarthii": "Oryza barthii genes (O.barthii_v1)",
    "vangularis": "Vigna angularis genes (Vigan1.1)",
    "mdgolden": "Malus domestica Golden genes (ASM211411v1)",
    "ccapsularis": "Corchorus capsularis genes (CCACVL1_1.0)",
    "omeridionalis": "Oryza meridionalis genes (Oryza_meridionalis_v1.3)",
    "csativus": "Cucumis sativus genes (ASM407v2)",
    "orufipogon": "Oryza rufipogon genes (OR_W1943)",
    "tastanley": "Triticum aestivum Stanley genes (PGSBv2.2_Stanley)",
    "cavellana": "Corylus avellana genes (CavTom2PMs-1.0)",
    "talancer": "Triticum aestivum Lancer genes (PGSBv2.0_Lancer)",
    "boleracea": "Brassica oleracea genes (BOL)",
    "olucimarinus": "Ostreococcus lucimarinus genes (ASM9206v1)",
    "atauschii": "Aegilops tauschii genes (Aet v4.0)",
    "osativa": "Oryza sativa Japonica Group genes (IRGSP-1.0)",
    "gsulphuraria": "Galdieria sulphuraria genes (ASM34128v1)",
    "athaliana": "Arabidopsis thaliana genes (TAIR10)",
    "dcarota": "Daucus carota genes (ASM162521v1)",
    "taweebil": "Triticum aestivum Weebill genes (EI_WeebilV1)",
    "vradiata": "Vigna radiata genes (Vradiata_ver6)",
    "alyrata": "Arabidopsis lyrata genes (v.1.0)",
    "taparagon": "Triticum aestivum Paragon genes (EI_paragon)",
    "atrichopoda": "Amborella trichopoda genes (AMTR1.0)",
    "olongistaminata": "Oryza longistaminata genes (O_longistaminata_v1.0)",
    "tajagger": "Triticum aestivum Jagger genes (PGSBv2.0_Jagger)",
    "bnapus": "Brassica napus genes (AST_PRJEB5043_v1)",
    "brapa": "Brassica rapa genes (Brapa_1.0)",
    "acomosus": "Ananas comosus genes (F153)",
    "obrachyantha": "Oryza brachyantha genes (Oryza_brachyantha.v1.4b)",
    "macuminata": "Musa acuminata genes (Musa_acuminata_v2)",
    "pdulcis": "Prunus dulcis genes (ALMONDv2)",
    "lperrieri": "Leersia perrieri genes (Lperr_V1.4)",
    "ssjinhua": " Pig - Jinhua genes (Jinhua_pig_v1)",
    "ssalar": " Atlantic salmon genes (Ssal_v3.1)",
    "sshampshire": " Pig - Hampshire genes (Hampshire_pig_v1)",
    "cpbellii": " Painted turtle genes (Chrysemys_picta_bellii-3.0.3)",
    "mlucifugus": " Microbat genes (Myoluc2.0)",
    "ggorilla": " Gorilla genes (gorGor4)",
    "lleishanense": " Leishan spiny toad genes (ASM966780v1)",
    "psinensis": " Chinese softshell turtle genes (PelSin_1.0)",
    "cjaponica": " Japanese quail genes (Coturnix_japonica_2.0)",
    "svulgaris": " Eurasian red squirrel genes (mSciVul1.1)",
    "nfurzeri": " Turquoise killifish genes (Nfu_20140520)",
    "dnovemcinctus": " Armadillo genes (Dasnov3.0)",
    "tctriunguis": " Three-toed box turtle genes (T_m_triunguis-2.0)",
    "pmajor": " Great Tit genes (Parus_major1.1)",
    "mauratus": " Golden Hamster genes (MesAur1.0)",
    "spartitus": " Bicolor damselfish genes (Stegastes_partitus-1.0.2)",
    "ssusmarc": " Pig USMARC genes (USMARCv1.0)",
    "mmulatta": " Macaque genes (Mmul_10)",
    "pcapensis": " Hyrax genes (proCap1)",
    "xcouchianus": " Monterrey platyfish genes (Xiphophorus_couchianus-4.0.1)",
    "acchrysaetos": " Golden eagle genes (bAquChr1.2)",
    "pabelii": " Sumatran orangutan genes (Susie_PABv2)",
    "vursinus": " Common wombat genes (bare-nosed_wombat_genome_assembly)",
    "fcatus": " Cat genes (Felis_catus_9.0)",
    "strutta": " Brown trout genes (fSalTru1.1)",
    "apolyacanthus": " Spiny chromis genes (ASM210954v1)",
    "kmarmoratus": " Mangrove rivulus genes (ASM164957v1)",
    "ojavanicus": " Javanese ricefish genes (OJAV_1.1)",
    "mpfuro": " Ferret genes (MusPutFur1.0)",
    "cjacchus": " White-tufted-ear marmoset genes (mCalJac1.pat.X)",
    "lcalcarifer": " Barramundi perch genes (ASB_HGAPassembly_v1)",
    "applatyrhynchos": " Duck genes (CAU_duck1.0)",
    "falbicollis": " Collared flycatcher genes (FicAlb1.5)",
    "mmurdjan": " Pinecone soldierfish genes (fMyrMur1.1)",
    "cgchok1gshd": " Chinese hamster CHOK1GS genes (CHOK1GS_HDv1)",
    "oprinceps": " Pika genes (OchPri2.0-Ens)",
    "gfortis": " Medium ground-finch genes (GeoFor_1.0)",
    "clumpus": " Lumpfish genes (fCycLum1.pri)",
    "eelectricus": " Electric eel genes (Ee_SOAP_WITH_SSPACE)",
    "mspretus": " Algerian mouse genes (SPRET_EiJ_v1)",
    "bmusculus": " Blue whale genes (mBalMus1.v2)",
    "odegus": " Degu genes (OctDeg1.0)",
    "shabroptila": " Kakapo genes (bStrHab1_v1.p)",
    "dlabrax": " European seabass genes (dlabrax2021)",
    "mleucophaeus": " Drill genes (Mleu.le_1.0)",
    "gmorhua": " Atlantic cod genes (gadMor3.0)",
    "csemilaevis": " Tongue sole genes (Cse_v1.0)",
    "rroxellana": " Golden snub-nosed monkey genes (Rrox_v1)",
    "aplatyrhynchos": " Mallard genes (ASM874695v1)",
    "hcomes": " Tiger tail seahorse genes (H_comes_QL1_v1)",
    "cccarpio": " Common carp genes (Cypcar_WagV4.0)",
    "panubis": " Olive baboon genes (Panubis1.0)",
    "dordii": " Kangaroo rat genes (Dord_2.0)",
    "ecaballus": " Horse genes (EquCab3.0)",
    "ssbamei": " Pig - Bamei genes (Bamei_pig_v1)",
    "psimus": " Greater bamboo lemur genes (Prosim_1.0)",
    "apercula": " Orange clownfish genes (Nemo_v1)",
    "smaximus": " Turbot genes (ASM1334776v1)",
    "mnemestrina": " Pig-tailed macaque genes (Mnem_1.0)",
    "mpahari": " Shrew mouse genes (PAHARI_EIJ_v1.1)",
    "acitrinellus": " Midas cichlid genes (Midas_v5)",
    "aocellaris": " Clown anemonefish genes (AmpOce1.0)",
    "cgobio": " Channel bull blenny genes (fCotGob3.1)",
    "sharrisii": " Tasmanian devil genes (mSarHar1.11)",
    "mochrogaster": " Prairie vole genes (MicOch1.0)",
    "pnattereri": " Red-bellied piranha genes (Pygocentrus_nattereri-1.0.2)",
    "mdomestica": " Opossum genes (ASM229v1)",
    "ngalili": " Upper Galilee mountains blind mole rat genes (S.galili_v1.0)",
    "csyrichta": " Tarsier genes (Tarsius_syrichta-2.0.1)",
    "dclupeoides": " Denticle herring genes (fDenClu1.1)",
    "uparryii": " Arctic ground squirrel genes (ASM342692v1)",
    "trubripes": " Fugu genes (fTakRub1.2)",
    "bbbison": " American bison genes (Bison_UMD1.0)",
    "cauratus": " Goldfish genes (ASM336829v1)",
    "psinus": " Vaquita genes (mPhoSin1.pri)",
    "omelastigma": " Indian medaka genes (Om_v0.7.RACA)",
    "csavignyi": " C.savignyi genes (CSAV 2.0)",
    "vpacos": " Alpaca genes (vicPac1)",
    "chircus": " Goat genes (ARS1)",
    "neugenii": " Wallaby genes (Meug_1.0)",
    "pvampyrus": " Megabat genes (pteVam1)",
    "gevgoodei": " Goodes thornscrub tortoise genes (rGopEvg1_v1.p)",
    "oaries": " Sheep (texel) genes (Oar_v3.1)",
    "otshawytscha": " Chinook salmon genes (Otsh_v1.0)",
    "cporcellus": " Guinea Pig genes (Cavpor3.0)",
    "ssmeishan": " Pig - Meishan genes (Meishan_pig_v1)",
    "cldingo": " Dingo genes (ASM325472v1)",
    "btaurus": " Cow genes (ARS-UCD1.3)",
    "hsapiens": " Human genes (GRCh38.p14)",
    "pformosa": " Amazon molly genes (Poecilia_formosa-5.1.2)",
    "easinus": " Donkey genes (ASM1607732v2)",
    "mspicilegus": " Steppe mouse genes (MUSP714)",
    "eeuropaeus": " Hedgehog genes (eriEur1)",
    "mmmarmota": " Alpine marmot genes (marMar2.1)",
    "oniloticus": " Nile tilapia genes (O_niloticus_UMD_NMBU)",
    "nscutatus": " Mainland tiger snake genes (TS10Xv2-PRI)",
    "cdromedarius": " Arabian camel genes (CamDro2)",
    "acalliptera": " Eastern happy genes (fAstCal1.2)",
    "ggallus": " Chicken genes (bGalGal1.mat.broiler.GRCg7b)",
    "pleo": " Lion genes (PanLeo1.0)",
    "bmutus": " Wild yak genes (BosGru_v2.0)",
    "cmilii": " Elephant shark genes (Callorhinchus_milii-6.1.3)",
    "catys": " Sooty mangabey genes (Caty_1.0)",
    "ptextilis": " Eastern brown snake genes (EBS10Xv2-PRI)",
    "pmarinus": " Lamprey genes (Pmarinus_7.0)",
    "xtropicalis": " Tropical clawed frog genes (UCB_Xtro_10.0)",
    "jjaculus": " Lesser Egyptian jerboa genes (JacJac1.0)",
    "slucioperca": " Pike-perch genes (SLUC_FBN_1)",
    "hgfemale": " Naked mole-rat female genes (Naked_mole-rat_maternal)",
    "celegans": " Caenorhabditis elegans (Nematode N2) genes (WBcel235)",
    "dleucas": " Beluga whale genes (ASM228892v3)",
    "sbboliviensis": " Bolivian squirrel monkey genes (SaiBol1.0)",
    "ppardus": " Leopard genes (PanPar1.0)",
    "okisutch": " Coho salmon genes (Okis_V2)",
    "mmurinus": " Mouse Lemur genes (Mmur_3.0)",
    "oarambouillet": " Sheep genes (ARS-UI_Ramb_v2.0)",
    "ptroglodytes": " Chimpanzee genes (Pan_tro_3.0)",
    "preticulata": " Guppy genes (Guppy_female_1.0_MT)",
    "ocuniculus": " Rabbit genes (OryCun2.0)",
    "amelanoleuca": " Giant panda genes (ASM200744v2)",
    "ipunctatus": " Channel catfish genes (IpCoco_1.2)",
    "ptaltaica": " Tiger genes (PanTig1.0)",
    "saurata": " Gilthead seabream genes (fSpaAur1.1)",
    "sspietrain": " Pig - Pietrain genes (Pietrain_pig_v1)",
    "nleucogenys": " Gibbon genes (Nleu_3.0)",
    "spunctatus": " Tuatara genes (ASM311381v1)",
    "ppaniscus": " Bonobo genes (panpan1.1)",
    "lchalumnae": " Coelacanth genes (LatCha1)",
    "tguttata": " Zebra finch genes (bTaeGut1_v1.p)",
    "pkingsleyae": " Paramormyrops kingsleyae genes (PKINGS_0.1)",
    "gaculeatus": " Stickleback genes (BROAD S1)",
    "umaritimus": " Polar bear genes (UrsMar_1.0)",
    "cvariegatus": " Sheepshead minnow genes (C_variegatus-1.0)",
    "sstibetan": " Pig - Tibetan genes (Tibetan_Pig_v2)",
    "sscrofa": " Pig genes (Sscrofa11.1)",
    "lbergylta": " Ballan wrasse genes (BallGen_V1)",
    "dmelanogaster": " Drosophila melanogaster (Fruit fly) genes (BDGP6.46)",
    "tbelangeri": " Tree Shrew genes (tupBel1)",
    "charengus": " Atlantic herring genes (Ch_v2.0.2)",
    "hhucho": " Huchen genes (ASM331708v1)",
    "nnaja": " Indian cobra genes (Nana_v5)",
    "sslandrace": " Pig - Landrace genes (Landrace_pig_v1)",
    "scerevisiae": " Saccharomyces cerevisiae genes (R64-1-1)",
    "bgrunniens": " Domestic yak genes (LU_Bosgru_v3.0)",
    "mmusculus": " Mouse genes (GRCm39)",
    "rnorvegicus": " Rat genes (mRatBN7.2)",
    "pmuralis": " Common wall lizard genes (PodMur_1.0)",
    "vvulpes": " Red fox genes (VulVul2.2)",
    "clfamiliaris": " Dog genes (ROS_Cfam_1.0)",
    "rferrumequinum": " Greater horseshoe bat genes (mRhiFer1_v1.p)",
    "pcinereus": " Koala genes (phaCin_unsw_v4.1)",
    "omykiss": " Rainbow trout genes (USDA_OmykA_1.1)",
    "lcrocea": " Large yellow croaker genes (L_crocea_2.0)",
    "cporosus": " Australian saltwater crocodile genes (CroPor_comp1)",
    "tnigroviridis": " Tetraodon genes (TETRAODON 8.0)",
    "etelfairi": " Lesser hedgehog tenrec genes (TENREC)",
    "loculatus": " Spotted gar genes (LepOcu1)",
    "mcaroli": " Ryukyu mouse genes (CAROLI_EIJ_v1.1)",
    "mmoschiferus": " Siberian musk deer genes (MosMos_v2_BIUU_UCD)",
    "smerianae": " Argentine black and white tegu genes (HLtupMer3)",
    "sdumerili": " Greater amberjack genes (Sdu_1.0)",
    "nbrichardi": " Lyretail cichlid genes (NeoBri1.0)",
    "osinensis": " Chinese medaka genes (ASM858656v1)",
    "eburgeri": " Hagfish genes (Eburgeri_3.2)",
    "chyarkandensis": " Yarkand deer genes (CEY_v1)",
    "atestudineus": " Climbing perch genes (fAnaTes1.2)",
    "mgallopavo": " Turkey genes (Turkey_5.1)",
    "ssrongchang": " Pig - Rongchang genes (Rongchang_pig_v1)",
    "abrachyrhynchus": " Pink-footed goose genes (ASM259213v1)",
    "uamericanus": " American black bear genes (ASM334442v1)",
    "cwagneri": " Chacoan peccary genes (CatWag_v2_BIUU_UCD)",
    "sldorsalis": " Yellowtail amberjack genes (Sedor1)",
    "nvison": " American mink genes (NNQGG.v01)",
    "cintestinalis": " C.intestinalis genes (KH)",
    "pcatodon": " Sperm whale genes (ASM283717v2)",
    "sformosus": " Asian bonytongue genes (fSclFor1.1)",
    "ttruncatus": " Dolphin genes (turTru1)",
    "clanigera": " Long-tailed chinchilla genes (ChiLan1.0)",
    "fheteroclitus": " Mummichog genes (Fundulus_heteroclitus-3.0.2)",
    "scaustralis": " African ostrich genes (ASM69896v1)",
    "xmaculatus": " Platyfish genes (X_maculatus-5.0-male)",
    "pmbairdii": " Northern American deer mouse genes (HU_Pman_2.1)",
    "olatipes": " Japanese medaka HdrR genes (ASM223467v1)",
    "cabingdonii": " Abingdon island giant tortoise genes (ASM359739v1)",
    "bsplendens": " Siamese fighting fish genes (fBetSpl5.2)",
    "oanatinus": " Platypus genes (mOrnAna1.p.v1)",
    "mfascicularis": " Crab-eating macaque genes (Macaca_fascicularis_6.0)",
    "rbieti": " Black snub-nosed monkey genes (ASM169854v1)",
    "elucius": " Northern pike genes (Eluc_v4)",
    "scanaria": " Common canary genes (SCA1)",
    "hburtoni": " Burtons mouthbrooder genes (AstBur1.0)",
    "marmatus": " Zig-zag eel genes (fMasArm1.2)",
    "drerio": " Zebrafish genes (GRCz11)",
    "pnyererei": " Makobe Island cichlid genes (PunNye1.0)",
    "acarolinensis": " Green anole genes (AnoCar2.0v2)",
    "amexicanus": " Mexican tetra genes (Astyanax_mexicanus-2.0)",
    "itridecemlineatus": " Squirrel genes (SpeTri2.0)",
    "bihybrid": " Hybrid - Bos Indicus genes (UOA_Brahman_1)",
    "anancymaae": " Mas night monkey genes (Anan_2.0)",
    "saraneus": " Shrew genes (sorAra1)",
    "pcoquereli": " Coquerels sifaka genes (Pcoq_1.0)",
    "llaticaudata": " Blue-ringed sea krait genes (latLat_1.0)",
    "ssberkshire": " Pig - Berkshire genes (Berkshire_pig_v1)",
    "mmonoceros": " Narwhal genes (NGI_Narwhal_1)",
    "platipinna": " Sailfin molly genes (P_latipinna-1.0)",
    "choffmanni": " Sloth genes (choHof1)",
    "sslargewhite": " Pig - Largewhite genes (Large_White_v1)",
    "ecalabaricus": " Reedfish genes (fErpCal1.1)",
    "lafricana": " Elephant genes (Loxafr3.0)",
    "csabaeus": " Vervet-AGM genes (ChlSab1.1)",
    "ogarnettii": " Bushbaby genes (OtoGar3)",
    "cimitator": " Panamanian white-faced capuchin genes (Cebus_imitator-1.0)",
    "sswuzhishan": " Pig - Wuzhishan genes (minipig_v1.0)",
    "mzebra": " Zebra mbuna genes (M_zebra_UMD2a)",
    "afumigatus": "Aspergillus fumigatus Af293 genes (ASM265v1)",
    "aniger": "Aspergillus niger genes (ASM285v2)",
    "gultimum": "Globisporangium ultimum genes (GCA000143045v1)",
    "aastaci": "Aphanomyces astaci genes (GCA000520075v1)",
    "chaemuloni": "[Candida] haemuloni genes (GCA002926055v1)",
    "foxysporum": "Fusarium oxysporum genes (FO2)",
    "bbassiana": "Beauveria bassiana genes (ASM168263v1)",
    "nfischeri": "Aspergillus fischeri NRRL 181 genes (ASM14964v1)",
    "ptriticirepentis": "Pyrenophora tritici-repentis Pt-1C-BFP genes (ASM14998v1)",
    "poryzae": "Magnaporthe oryzae genes (GCA900474545v2)",
    "cpseudohaemulonis": "[Candida] pseudohaemulonii genes (GCA003013735v1)",
    "agossypii": "Ashbya gossypii genes (ASM9102v1)",
    "moryzae": "Magnaporthe oryzae genes (MG8)",
    "afumigatusa1163": "Aspergillus fumigatus A1163 genes (ASM15014v1)",
    "bcinerea": "Botrytis cinerea B05.10 genes (ASM83294v1)",
    "fculmorum": "Fusarium culmorum UK99 genes (EF 1)",
    "spombe": "Schizosaccharomyces pombe genes (ASM294v2)",
    "ncrassa": "Neurospora crassa genes (NC12)",
    "fgraminearum": "Fusarium graminearum str. PH-1 genes (RR1)",
    "tvirens": "Trichoderma virens genes (ASM17099v1)",
    "anidulans": "Aspergillus nidulans genes (ASM1142v1)",
    "ffujikuroi": "Fusarium fujikuroi genes (EF 1)",
    "cparapsilosis": "Candida parapsilosis genes (GCA000182765v2)",
    "fpseudograminearum": "Fusarium pseudograminearum genes (FP7)",
    "fsolani": "Fusarium solani genes (v2.0)",
    "scryophilus": "Schizosaccharomyces cryophilus genes (SCY4)",
    "mviolaceum": "Microbotryum violaceum genes (M_violaceum_V1)",
    "ssclerotiorum": "Sclerotinia sclerotiorum genes (ASM14694v1)",
    "kpastoris": "Komagataella pastoris genes (ASM2700v1)",
    "cgloeosporioides": "Colletotrichum gloeosporioides genes (Colletotrichum gloeosporioides Nara gc-5)",
    "cauris": "Candida auris genes (GCA002759435v2)",
    "aoryzae": "Aspergillus oryzae RIB40 genes (ASM18445v3)",
    "ztritici": "Zymoseptoria tritici genes (MG2)",
    "fverticillioides": "Fusarium verticillioides genes (ASM14955v1)",
    "cglabrata": "Candida glabrata genes (GCA000002545v2)",
    "pteres": "Pyrenophora teres genes (PyrTer_1.0)",
    "aclavatus": "Aspergillus clavatus NRRL 1 genes (ASM271v1)",
    "dseptosporum": "Dothistroma septosporum genes (Dothistroma septosporum NZE10 v1.0)",
    "aterreus": "Aspergillus terreus NIH2624 genes (ASM14961v1)",
    "calbicans": "Candida albicans genes (GCA000182965v3)",
    "tmelanosporum": "Tuber melanosporum genes (ASM15164v1)",
    "mpoae": "Magnaporthe poae genes (Mag_poae_ATCC_64411_V1)",
    "ptriticina": "Puccinia triticina genes (ASM15152v1)",
    "chigginsianum": "Colletotrichum higginsianum genes (ASM31379v2)",
    "cneoformans": "Cryptococcus neoformans var. neoformans JEC21 genes (ASM9104v1)",
    "mlaricipopulina": "Melampsora larici-populina genes (v1.0)",
    "umaydis": "Ustilago maydis genes (Umaydis521_2.0)",
    "sreilianum": "Sporisorium reilianum genes (ASM23024v1)",
    "ctropicalis": "Candida tropicalis genes (GCA000006335v3)",
    "hcapsulatum": "Histoplasma capsulatum genes (GCA000170615v1)",
    "ylipolytica": "Yarrowia lipolytica genes (ASM252v1)",
    "pgraminisug99": "Puccinia graminis Ug99 genes (v1)",
    "ainvadans": "Aphanomyces invadans genes (GCA000520115v1)",
    "lmaculans": "Leptosphaeria maculans genes (ASM23037v1)",
    "vdahliae": "Verticillium dahliae genes (ASM15067v2)",
    "aflavus": "Aspergillus flavus NRRL3357 genes (JCVI-afl1-v2.0)",
    "soctosporus": "Schizosaccharomyces octosporus genes (SO6)",
    "vdahliaejr2": "Verticillium dahliae JR2 genes (VDAG_JR2v.4.0)",
    "pnodorum": "Phaeosphaeria nodorum genes (ASM14691v1)",
    "cgraminicola": "Colletotrichum graminicola genes (C_graminicola_M1_001_V1)",
    "corbiculare": "Colletotrichum orbiculare genes (Corbiculare240422v01)",
    "ggraminis": "Gaeumannomyces tritici R3-111a-1 genes (Gae_graminis_V2)",
    "treesei": "Trichoderma reesei genes (v2.0)",
    "sjaponicus": "Schizosaccharomyces japonicus genes (SJ5)",
    "pchrysosporium": "Phanerochaete chrysosporium genes (GCA000167175v1)",
    "bgraminis": "Blumeria graminis genes (EF2)",
    "cduobushaemulonis": "Candida duobushaemulonis genes (GCA002926085v1)",
    "pgraminis": "Puccinia graminis genes (ASM14992v1)",
    "pstriiformis": "Puccinia striiformis f. sp. tritici PST-130 str. Race 130 genes (PST-130_1.0)",
}

SUPPORTED_DIVISIONS = ("plants", "animals", "fungi", "protists", "metazoa")

BIOMART_ENDPOINTS: Dict[str, Dict[str, str]] = {
    "plants": {
        "mart_url": "https://plants.ensembl.org/biomart/martservice",
        "datasets_url": "https://plants.ensembl.org/biomart/martservice?type=datasets&requestid=biomaRt&mart=plants_mart",
        "schema": "plants_mart",
        "dataset_suffix": "_eg_gene",
    },
    "animals": {
        "mart_url": "https://www.ensembl.org/biomart/martservice",
        "datasets_url": "https://www.ensembl.org/biomart/martservice?type=datasets&requestid=biomaRt&mart=ENSEMBL_MART_ENSEMBL",
        "schema": "default",
        "dataset_suffix": "_gene_ensembl",
    },
    "fungi": {
        "mart_url": "https://fungi.ensembl.org/biomart/martservice",
        "datasets_url": "https://fungi.ensembl.org/biomart/martservice?type=datasets&requestid=biomaRt&mart=fungi_mart",
        "schema": "fungi_mart",
        "dataset_suffix": "_eg_gene",
    },
    "protists": {
        "mart_url": "https://protists.ensembl.org/biomart/martservice",
        "datasets_url": "https://protists.ensembl.org/biomart/martservice?type=datasets&requestid=biomaRt&mart=protists_mart",
        "schema": "protists_mart",
        "dataset_suffix": "_eg_gene",
    },
    "metazoa": {
        "mart_url": "https://metazoa.ensembl.org/biomart/martservice",
        "datasets_url": "https://metazoa.ensembl.org/biomart/martservice?type=datasets&requestid=biomaRt&mart=metazoa_mart",
        "schema": "metazoa_mart",
        "dataset_suffix": "_eg_gene",
    },
}

_ORGANISM_KEYS_ORDERED = list(organisms.keys())
_PLANTS_END_IDX = _ORGANISM_KEYS_ORDERED.index("lperrieri")
_ANIMALS_END_IDX = _ORGANISM_KEYS_ORDERED.index("mzebra")

_PLANT_CODES = set(_ORGANISM_KEYS_ORDERED[: _PLANTS_END_IDX + 1])
_ANIMAL_CODES = set(_ORGANISM_KEYS_ORDERED[_PLANTS_END_IDX + 1 : _ANIMALS_END_IDX + 1])
_PROTIST_CODES = {"gultimum", "aastaci", "ainvadans"}
_FUNGI_CODES = set(_ORGANISM_KEYS_ORDERED[_ANIMALS_END_IDX + 1 :]) - _PROTIST_CODES

# Curated bidirectional crosswalk: ensembl_code -> (kegg_code, ncbi_taxid)
_CURATED_SPECIES_MAP: Dict[str, tuple[str, str]] = {
    # Plants & Algae
    "athaliana": ("ath", "3702"),
    "alyrata": ("aly", "81972"),
    "osativa": ("osa", "39947"),
    "oindica": ("dosa", "39946"),
    "obrachyantha": ("obr", "4533"),
    "zmays": ("zma", "4577"),
    "sbicolor": ("sbi", "4558"),
    "sitalica": ("sita", "4555"),
    "sviridis": ("svs", "4556"),
    "bdistachyon": ("bdi", "15368"),
    "taestivum": ("taes", "4565"),
    "tdicoccoides": ("tdc", "85692"),
    "atauschii": ("ats", "37682"),
    "hvulgare": ("hvu", "4513"),
    "gmax": ("gmx", "3847"),
    "mtruncatula": ("mtr", "3880"),
    "pvulgaris": ("pvu", "3885"),
    "vradiata": ("vra", "157791"),
    "vangularis": ("var", "3914"),
    "langustifolius": ("lang", "3871"),
    "psativum": ("psat", "3888"),
    "cajanus": ("ccaj", "3821"),
    "slycopersicum": ("sly", "4081"),
    "stuberosum": ("sot", "4113"),
    "cannuum": ("cann", "4072"),
    "nattenuata": ("nau", "49451"),
    "bnapus": ("bna", "3708"),
    "brapa": ("brp", "3711"),
    "boleracea": ("boe", "3712"),
    "csativa": ("csat", "90675"),
    "esalsugineum": ("eus", "72664"),
    "vvinifera": ("vvi", "29760"),
    "ptrichocarpa": ("pop", "3694"),
    "mdgolden": ("mdm", "3750"),
    "ppersica": ("pper", "3760"),
    "pavium": ("pavi", "42229"),
    "pdulcis": ("pdul", "3755"),
    "rchinensis": ("rcn", "74649"),
    "csativus": ("csv", "3659"),
    "cmelo": ("cmo", "3656"),
    "clanatus": ("cla", "3654"),
    "tcacao": ("tcc", "3641"),
    "graimondii": ("gra", "29730"),
    "mesculenta": ("mesc", "3983"),
    "egrandis": ("egr", "71139"),
    "bvulgaris": ("bvg", "161934"),
    "cquinoa": ("cqo", "63459"),
    "hannuus": ("han", "4232"),
    "lsativa": ("lsv", "4236"),
    "dcarota": ("dcr", "4039"),
    "oeuropaea": ("oeu", "4146"),
    "sindicum": ("sind", "4182"),
    "cclementina": ("cic", "85681"),
    "jregia": ("jre", "51240"),
    "pvera": ("pvy", "55513"),
    "psomniferum": ("psom", "3469"),
    "csfemale": ("csav", "3483"),
    "macuminata": ("mus", "4641"),
    "acomosus": ("acan", "4615"),
    "aofficinalis": ("aof", "4686"),
    "atrichopoda": ("atr", "13333"),
    "ppatens": ("ppp", "3218"),
    "smoellendorffii": ("smo", "88036"),
    "mpolymorpha": ("mpo", "3197"),
    "creinhardtii": ("cre", "3055"),
    "olucimarinus": ("olu", "436017"),
    "cmerolae": ("cme", "280699"),
    "gsulphuraria": ("gsl", "130081"),
    "ccrispus": ("ccp", "2769"),
    # Vertebrates & Model Metazoans / Yeast (Ensembl main)
    "hsapiens": ("hsa", "9606"),
    "mmusculus": ("mmu", "10090"),
    "rnorvegicus": ("rno", "10116"),
    "drerio": ("dre", "7955"),
    "dmelanogaster": ("dme", "7227"),
    "celegans": ("cel", "6239"),
    "scerevisiae": ("sce", "4932"),
    "ggallus": ("gga", "9031"),
    "mgallopavo": ("mgp", "9103"),
    "aplatyrhynchos": ("apla", "8839"),
    "tguttata": ("tgu", "59729"),
    "btaurus": ("bta", "9913"),
    "sscrofa": ("ssc", "9823"),
    "oaries": ("oas", "9940"),
    "chircus": ("chx", "9925"),
    "ecaballus": ("ecb", "9796"),
    "clfamiliaris": ("cfa", "9615"),
    "fcatus": ("fca", "9685"),
    "ocuniculus": ("ocu", "9986"),
    "cporcellus": ("cpoc", "10141"),
    "mauratus": ("maua", "10036"),
    "mmulatta": ("mcc", "9544"),
    "mfascicularis": ("mcf", "9541"),
    "ptroglodytes": ("ptr", "9598"),
    "ppaniscus": ("pps", "9597"),
    "ggorilla": ("ggo", "9593"),
    "pabelii": ("pon", "9601"),
    "panubis": ("panu", "9555"),
    "cjacchus": ("cjc", "9483"),
    "xtropicalis": ("xtr", "8364"),
    "acarolinensis": ("acs", "28377"),
    "ssalar": ("sasa", "8030"),
    "omykiss": ("omy", "8022"),
    "oniloticus": ("ola_oni", "8128"),
    "olatipes": ("ola", "8090"),
    "trubripes": ("tru", "31033"),
    "gmorhua": ("gmo", "8049"),
    "mdomestica": ("mdo", "13616"),
    "oanatinus": ("oaa", "9258"),
    # Fungi & Protists
    "afumigatus": ("afm", "330879"),
    "aniger": ("ang", "5061"),
    "anidulans": ("ani", "227321"),
    "aoryzae": ("aor", "510516"),
    "aflavus": ("afv", "332952"),
    "aclavatus": ("acla", "344612"),
    "aterreus": ("ate", "341663"),
    "nfischeri": ("nfi", "331117"),
    "spombe": ("spo", "4896"),
    "sjaponicus": ("sja", "402676"),
    "soctosporus": ("soc", "483514"),
    "scryophilus": ("scry", "653667"),
    "ncrassa": ("ncr", "5141"),
    "calbicans": ("cal", "5476"),
    "cglabrata": ("cgr", "5478"),
    "cparapsilosis": ("cpal", "5480"),
    "ctropicalis": ("ctp", "5482"),
    "cauris": ("caur", "498019"),
    "ylipolytica": ("yli", "284591"),
    "kpastoris": ("ppa", "4922"),
    "agossypii": ("ago", "33169"),
    "cneoformans": ("cne", "214684"),
    "bcinerea": ("bfu", "332648"),
    "ssclerotiorum": ("ssl", "665079"),
    "fgraminearum": ("fgr", "229533"),
    "foxysporum": ("fox", "426428"),
    "fverticillioides": ("fvr", "334819"),
    "ffujikuroi": ("ffu", "1279085"),
    "fpseudograminearum": ("fpu", "1028729"),
    "moryzae": ("mgr", "242507"),
    "poryzae": ("mgr", "318829"),
    "umaydis": ("uma", "237631"),
    "ztritici": ("ztr", "336722"),
    "pgraminis": ("pgr", "29813"),
    "ptriticirepentis": ("ptrp", "426418"),
    "pnodorum": ("pno", "321614"),
    "lmaculans": ("lma", "985895"),
    "vdahliae": ("vda", "27337"),
    "treesei": ("tre", "51453"),
    "bbassiana": ("bba", "655819"),
    "mlaricipopulina": ("uma_mlp", "747676"),
}
# Fix Nile tilapia & Melampsora exact KEGG 3-letter codes
_CURATED_SPECIES_MAP["oniloticus"] = ("onl", "8128")
_CURATED_SPECIES_MAP["mlaricipopulina"] = ("mlr", "747676")

_KEGG_TO_ENSEMBL: Dict[str, str] = {}
_TAXID_TO_ENSEMBL: Dict[str, str] = {}
for _ens, (_kegg, _tax) in _CURATED_SPECIES_MAP.items():
    if _kegg and _kegg not in _KEGG_TO_ENSEMBL:
        _KEGG_TO_ENSEMBL[_kegg.lower()] = _ens
    if _tax and _tax not in _TAXID_TO_ENSEMBL:
        _TAXID_TO_ENSEMBL[_tax] = _ens
# Common alternate yeast/fungal strain taxids
_TAXID_TO_ENSEMBL.setdefault("559292", "scerevisiae")
_TAXID_TO_ENSEMBL.setdefault("284812", "spombe")
_TAXID_TO_ENSEMBL.setdefault("367110", "ncrassa")
_TAXID_TO_ENSEMBL.setdefault("237561", "calbicans")
_TAXID_TO_ENSEMBL.setdefault("746128", "afumigatus")


@dataclass(frozen=True)
class SpeciesMetadata:
    """Resolved species identifiers across Ensembl BioMart, KEGG, and NCBI."""

    input_species: str
    ensembl_code: str
    scientific_name: str
    division: str
    biomart_url: str
    biomart_datasets_url: str
    biomart_schema: str
    biomart_dataset: str
    kegg_code: Optional[str] = None
    taxid: Optional[str] = None


def _infer_division_for_code(ensembl_code: str, requested_division: Optional[str] = None) -> str:
    """Infer Ensembl Genomes / Ensembl division for a species code."""
    req = str(requested_division or "").strip().lower()
    if req in SUPPORTED_DIVISIONS:
        # Auto-correct when a user leaves default 'plants' or 'animals' on a known species in another division
        if ensembl_code in _FUNGI_CODES:
            return "fungi"
        if ensembl_code in _PROTIST_CODES:
            return "protists"
        if ensembl_code in _PLANT_CODES and req != "plants":
            return "plants"
        if ensembl_code in _ANIMAL_CODES and req != "animals":
            return "animals"
        return req

    if ensembl_code in _PLANT_CODES:
        return "plants"
    if ensembl_code in _ANIMAL_CODES:
        return "animals"
    if ensembl_code in _FUNGI_CODES:
        return "fungi"
    if ensembl_code in _PROTIST_CODES:
        return "protists"
    return "plants"


def _extract_binomial_name(description: str) -> str:
    """Extract Genus species from an organisms description string."""
    clean = str(description or "").strip()
    clean = re.sub(r"\s+genes\s*\(.*$", "", clean, flags=re.IGNORECASE).strip()
    clean = clean.strip("[]")
    parts = clean.split()
    if len(parts) >= 2 and parts[0][0].isupper() and parts[1].islower():
        return f"{parts[0]} {parts[1]}"
    return clean


def _default_species_cache_file(cache_dir: Optional[str] = None) -> Path:
    """Resolve and create the writable local JSON cache path for KEGG organism metadata."""
    if cache_dir:
        base = Path(cache_dir)
    else:
        base = Path.home() / ".cache" / "pyseqrna" / "annotations"
    try:
        base.mkdir(parents=True, exist_ok=True)
        return base / "kegg_organisms_cache.json"
    except OSError:
        fallback = Path(tempfile.gettempdir()) / "pyseqrna_annotation_cache"
        fallback.mkdir(parents=True, exist_ok=True)
        return fallback / "kegg_organisms_cache.json"


def _lookup_kegg_organism_online(
    query: str,
    scientific_name: str = "",
    cache_dir: Optional[str] = None,
) -> tuple[Optional[str], Optional[str]]:
    """
    Resolve ``(kegg_code, taxid)`` dynamically against KEGG REST ``list/organism`` + ``info/{org}``,
    caching results locally so repeated runs require zero network calls.
    """
    import requests

    cache_file = _default_species_cache_file(cache_dir)
    cached: Dict[str, Dict[str, str]] = {}
    if cache_file.exists():
        try:
            cached = json.loads(cache_file.read_text(encoding="utf-8"))
        except Exception:
            cached = {}

    cache_key = f"{query.lower()}|{scientific_name.lower()}"
    if cache_key in cached:
        entry = cached[cache_key]
        return entry.get("kegg_code") or None, entry.get("taxid") or None

    try:
        resp = requests.get("https://rest.kegg.jp/list/organism", timeout=20)
        resp.raise_for_status()
        kegg_match: Optional[str] = None
        q_lower = query.strip().lower()
        sci_lower = scientific_name.strip().lower()

        for line in resp.text.splitlines():
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            code = parts[1].strip()
            names = parts[2].strip().lower()
            if code.lower() == q_lower:
                kegg_match = code
                break
            if sci_lower and (names.startswith(sci_lower) or f"({sci_lower})" in names):
                kegg_match = code
                break

        found_taxid: Optional[str] = None
        if kegg_match:
            info_resp = requests.get(f"https://rest.kegg.jp/info/{kegg_match}", timeout=15)
            if info_resp.ok:
                tax_match = re.search(r"TAX:\s*(\d+)", info_resp.text)
                if tax_match:
                    found_taxid = tax_match.group(1)

        cached[cache_key] = {"kegg_code": kegg_match or "", "taxid": found_taxid or ""}
        try:
            cache_file.write_text(json.dumps(cached, indent=2), encoding="utf-8")
        except OSError:
            pass
        return kegg_match, found_taxid
    except Exception:
        return None, None


def resolve_species_info(
    species: str,
    organism_type: Optional[str] = None,
    taxid: Optional[str] = None,
    kegg_code: Optional[str] = None,
    allow_network: bool = True,
    cache_dir: Optional[str] = None,
) -> SpeciesMetadata:
    """
    Resolve an input species identifier (Ensembl code like ``'athaliana'``, KEGG code like
    ``'ath'``, NCBI TaxID like ``'3702'``, or scientific name) into unified metadata for
    BioMart, KEGG, and NCBI GO endpoints.
    """
    raw = str(species or "").strip()
    key = raw.lower()

    resolved_ensembl = key
    if key in organisms:
        resolved_ensembl = key
    elif key in _KEGG_TO_ENSEMBL:
        resolved_ensembl = _KEGG_TO_ENSEMBL[key]
    elif key in _TAXID_TO_ENSEMBL:
        resolved_ensembl = _TAXID_TO_ENSEMBL[key]
    else:
        # Try matching scientific/common name substring in organisms registry
        for code, desc in organisms.items():
            binomial = _extract_binomial_name(desc).lower()
            if key == binomial:
                resolved_ensembl = code
                break

    division = _infer_division_for_code(resolved_ensembl, organism_type)
    endpoint = BIOMART_ENDPOINTS[division]
    dataset = f"{resolved_ensembl}{endpoint['dataset_suffix']}"

    desc = organisms.get(resolved_ensembl, raw)
    scientific_name = _extract_binomial_name(desc)

    curated_kegg, curated_taxid = _CURATED_SPECIES_MAP.get(resolved_ensembl, (None, None))
    final_kegg = str(kegg_code).strip().lower() if kegg_code else curated_kegg
    final_taxid = str(taxid).strip() if taxid else curated_taxid

    # If user passed a numeric taxid directly as --species
    if not final_taxid and key.isdigit():
        final_taxid = key
    # If user passed a 3/4-letter KEGG code not in organisms
    if not final_kegg and resolved_ensembl not in organisms and re.fullmatch(r"[a-z]{3,4}", key):
        final_kegg = key

    if allow_network and (not final_kegg or not final_taxid):
        net_kegg, net_taxid = _lookup_kegg_organism_online(
            query=final_kegg or raw,
            scientific_name=scientific_name if resolved_ensembl in organisms else raw,
            cache_dir=cache_dir,
        )
        if not final_kegg and net_kegg:
            final_kegg = net_kegg
        if not final_taxid and net_taxid:
            final_taxid = net_taxid

    return SpeciesMetadata(
        input_species=raw,
        ensembl_code=resolved_ensembl,
        scientific_name=scientific_name,
        division=division,
        biomart_url=endpoint["mart_url"],
        biomart_datasets_url=endpoint["datasets_url"],
        biomart_schema=endpoint["schema"],
        biomart_dataset=dataset,
        kegg_code=final_kegg,
        taxid=final_taxid,
    )


__author__ = "Naveen Duhan"
