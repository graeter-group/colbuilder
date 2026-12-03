"""
Crosslink detection utilities for inferring structure types from PDB files.

This module provides functionality to detect crosslink types in collagen
structures by analyzing residue names in PDB files. It's used primarily
for topology-only mode to determine the appropriate force field parameters.
"""

from pathlib import Path
from typing import Set, List, Dict, Tuple, Optional
import shutil
import numpy as np

from colbuilder.core.utils.logger import setup_logger

LOG = setup_logger(__name__)


class CrosslinkDetector:
    """
    Detect and classify crosslink types in collagen structures.
    
    This class analyzes PDB files to identify crosslink residues and infer
    the crosslink type (D=divalent, T=trivalent, or M=mixed) based on the 
    residues present in the structure.
    """
    
    # Divalent crosslink residues (D-type)
    DIVALENT_RESIDUES = {
        'LY4', 'LX4', 'L4Y', 'L4X',
        'LY5', 'LX5', 'L5Y', 'L5X',
        'LGX', 'LPS',
        'AGS', 'APD',
        'LZS', 'LZD',
        'DTY',
        'DTF',
    }
    
    # Trivalent crosslink residues (T-type)
    TRIVALENT_RESIDUES = {
        'LYX', 'LXY', 'LYY', 'LXX',
        'LY2', 'LX2',
        'LY3', 'LX3', 'L3Y', 'L2Y', 'L3X', 'L2X',
    }
    
    ALL_CROSSLINK_RESIDUES = DIVALENT_RESIDUES | TRIVALENT_RESIDUES

    # Map user-facing crosslink type names (as specified in the config via
    # n_term_type / c_term_type) to the expected structure category.
    # 'D' = divalent (two participating residues), 'T' = trivalent (three).
    DIVALENT_TYPES = {
        'HLKNL', 'LKNL', 'deHLNL', 'deHHLNL',
        'Pentosidine', 'Glucosepane', 'MOLD',
        'DiTyrosineFromPhe',
    }
    TRIVALENT_TYPES = {
        'PYD', 'DPD', 'PYL', 'DPL',
    }

    # Type names that explicitly mean "no crosslink" and should be skipped
    # when validating against the structure.
    NO_CROSSLINK_TYPES = {'NONE', 'NOCROSS'}

    @classmethod
    def detect_structure_type(cls, pdb_path: Path) -> str:
        """
        Detect the overall crosslink type from a PDB file.
        
        Analyzes the entire structure (regardless of MODEL records) to determine
        what type of crosslinks are present.
        
        Args:
            pdb_path: Path to PDB file
            
        Returns:
            Structure type: 'D' (divalent), 'T' (trivalent), 'M' (mixed), or 'D' (default)
        """
        residues = cls.get_all_residues(pdb_path)
        
        if not residues:
            LOG.warning(f"No residues found in {pdb_path}")
            return 'D'
        
        divalent_found = bool(residues & cls.DIVALENT_RESIDUES)
        trivalent_found = bool(residues & cls.TRIVALENT_RESIDUES)
        
        if divalent_found and trivalent_found:
            LOG.info("Mixed crosslinks detected (both divalent and trivalent)")
            return 'M'  # Mixed
        elif trivalent_found:
            LOG.info("Trivalent crosslinks detected")
            return 'T'
        elif divalent_found:
            LOG.info("Divalent crosslinks detected")
            return 'D'
        else:
            # No crosslinks found - could be a non-crosslinked structure
            LOG.info("No crosslinks detected, using default type D")
            return 'D'  # Default to divalent

    @classmethod
    def categorize_type(cls, type_name: Optional[str]) -> Optional[str]:
        """
        Map a user-facing crosslink type name to a structure category.

        Args:
            type_name: Crosslink type as specified in the config (e.g. "HLKNL",
                "PYD"). May be None or a "no crosslink" placeholder.

        Returns:
            'D' for divalent types, 'T' for trivalent types, or None when the
            type is empty, a "no crosslink" placeholder, or unrecognized.
        """
        if not type_name:
            return None
        name = str(type_name).strip()
        if name.upper() in cls.NO_CROSSLINK_TYPES:
            return None
        if name in cls.DIVALENT_TYPES:
            return 'D'
        if name in cls.TRIVALENT_TYPES:
            return 'T'
        return None

    @classmethod
    def validate_against_specified_types(
        cls,
        pdb_path: Path,
        specified_types: List[Optional[str]],
    ) -> None:
        """
        Check that the crosslinks present in a PDB match the specified types.

        This guards against a common mistake where a user supplies a PDB that
        contains, for example, trivalent (PYD) crosslinks while specifying a
        divalent crosslink type (e.g. HLKNL) in the configuration, or vice
        versa.

        Validation is skipped (no error raised) when:
          - no crosslink types are specified (or all are "NONE"/"NOCROSS"),
          - none of the specified types are recognized,
          - the PDB contains no crosslink residues at all.

        Args:
            pdb_path: Path to the input PDB file.
            specified_types: Crosslink type names from the config, e.g.
                ``[config.n_term_type, config.c_term_type]``.

        Raises:
            GeometryGenerationError: If the structure contains crosslink
                residues whose category was not requested by the specified
                types (error code ``GEO_ERR_008``).
        """
        # Import here to avoid a circular import at module load time.
        from colbuilder.core.utils.exceptions import GeometryGenerationError

        expected_categories: Set[str] = set()
        recognized_types: List[str] = []
        for type_name in specified_types:
            category = cls.categorize_type(type_name)
            if category is not None:
                expected_categories.add(category)
                recognized_types.append(str(type_name).strip())

        # Nothing meaningful to validate against.
        if not expected_categories:
            LOG.debug(
                "Skipping crosslink type validation: no recognized crosslink "
                "types were specified"
            )
            return

        residues = cls.get_all_residues(pdb_path)
        divalent_found = sorted(residues & cls.DIVALENT_RESIDUES)
        trivalent_found = sorted(residues & cls.TRIVALENT_RESIDUES)

        detected_categories: Set[str] = set()
        if divalent_found:
            detected_categories.add('D')
        if trivalent_found:
            detected_categories.add('T')

        # No crosslinks in the structure: cannot (and need not) validate types.
        if not detected_categories:
            LOG.debug(
                "Skipping crosslink type validation: no crosslink residues "
                "found in %s", pdb_path
            )
            return

        # The PDB contains a category of crosslink that was not requested.
        if not detected_categories.issubset(expected_categories):
            category_labels = {'D': 'divalent', 'T': 'trivalent'}
            detected_label = ", ".join(
                category_labels[c] for c in sorted(detected_categories)
            )
            expected_label = ", ".join(
                category_labels[c] for c in sorted(expected_categories)
            )
            detected_residues = sorted(set(divalent_found) | set(trivalent_found))

            message = (
                f"The crosslinks found in '{pdb_path}' do not match the "
                f"specified crosslink types.\n"
                f"  Specified types: {', '.join(recognized_types)} "
                f"(expected {expected_label} crosslinks)\n"
                f"  Detected in PDB: {detected_label} crosslink residues "
                f"{detected_residues}\n"
                f"Update n_term_type/c_term_type to match the structure, or "
                f"provide a PDB whose crosslinks match the specified types."
            )
            LOG.error(message)
            raise GeometryGenerationError(
                message=message,
                error_code="GEO_ERR_008",
                context={
                    "pdb_file": str(pdb_path),
                    "specified_types": recognized_types,
                    "expected_categories": sorted(expected_categories),
                    "detected_categories": sorted(detected_categories),
                    "detected_residues": detected_residues,
                },
            )

        LOG.debug(
            "Crosslink type validation passed: specified %s, detected %s",
            sorted(expected_categories), sorted(detected_categories),
        )

    @classmethod
    def get_all_residues(cls, pdb_path: Path) -> Set[str]:
        """
        Extract all unique residue names from a PDB file.
        
        Scans the entire PDB file (all models, all chains) and returns
        the set of all unique residue names found.
        
        Args:
            pdb_path: Path to PDB file
            
        Returns:
            Set of unique residue names (3-letter codes)
        """
        residues = set()
        
        try:
            with open(pdb_path, 'r') as f:
                for line in f:
                    if line.startswith(('ATOM', 'HETATM')):
                        if len(line) >= 20:
                            resname = line[17:20].strip()
                            residues.add(resname)
            
            crosslinks_found = residues & cls.ALL_CROSSLINK_RESIDUES
            if crosslinks_found:
                LOG.debug(f"Crosslink residues present: {sorted(crosslinks_found)}")
            
            return residues
            
        except Exception as e:
            LOG.error(f"Error reading PDB file {pdb_path}: {e}")
            return set()
    
    @classmethod
    def get_model_ids(cls, pdb_path: Path) -> List[int]:
        """
        Extract all model IDs from a PDB file.
        
        Args:
            pdb_path: Path to PDB file
            
        Returns:
            List of model IDs found in the file (sorted)
        """
        model_ids = []
        
        try:
            with open(pdb_path, 'r') as f:
                for line in f:
                    if line.startswith('MODEL'):
                        try:
                            model_id = int(line.split()[1])
                            model_ids.append(model_id)
                        except (IndexError, ValueError):
                            continue
            
            return sorted(model_ids)
            
        except Exception as e:
            LOG.error(f"Error reading PDB file {pdb_path}: {e}")
            return []
    
    @classmethod
    def has_model_records(cls, pdb_path: Path) -> bool:
        """
        Check if a PDB file contains MODEL/ENDMDL records.
        
        Args:
            pdb_path: Path to PDB file
            
        Returns:
            True if MODEL records are present, False otherwise
        """
        try:
            with open(pdb_path, 'r') as f:
                for line in f:
                    if line.startswith('MODEL'):
                        return True
            return False
        except Exception as e:
            LOG.error(f"Error checking for MODEL records: {e}")
            return False
    
    @classmethod
    def detect_crosslinks_in_models(cls, model_dir: Path) -> Dict[int, List[Tuple[str, int, np.ndarray]]]:
        """
        Detect crosslink positions in all extracted model PDB files.
        
        Returns a dictionary mapping model_id to list of (resname, atom_num, position) tuples
        for crosslink residues.
        
        Args:
            model_dir: Directory containing extracted model PDB files
            
        Returns:
            Dictionary: {model_id: [(resname, atom_num, xyz_coords), ...]}
        """
        crosslink_data = {}
        
        model_files = sorted(model_dir.glob("*.pdb"))
        
        for model_file in model_files:
            if model_file.stem.endswith('.caps'):
                continue
            
            try:
                model_id = int(model_file.stem)
            except ValueError:
                continue
            
            crosslinks = []
            
            with open(model_file, 'r') as f:
                for line in f:
                    if not line.startswith(('ATOM', 'HETATM')):
                        continue
                    
                    resname = line[17:20].strip()
                    
                    if resname in cls.ALL_CROSSLINK_RESIDUES:
                        try:
                            atom_num = int(line[6:11])
                            x = float(line[30:38])
                            y = float(line[38:46])
                            z = float(line[46:54])
                            position = np.array([x, y, z])
                            
                            crosslinks.append((resname, atom_num, position))
                        except (ValueError, IndexError):
                            continue
            
            if crosslinks:
                crosslink_data[model_id] = crosslinks
                LOG.debug(f"Model {model_id}: found {len(crosslinks)} crosslink atoms")
        
        return crosslink_data

    @classmethod
    def find_crosslink_connections(
        cls, 
        model_dir: Path, 
        cutoff: float = 5.0
    ) -> Dict[int, Set[int]]:
        """
        Find connections between models based on crosslink proximity.
        
        Two models are connected if any of their crosslink atoms are within
        the cutoff distance.
        
        Args:
            model_dir: Directory containing extracted model PDB files
            cutoff: Distance cutoff in Angstroms for crosslink connection
            
        Returns:
            Dictionary mapping model_id to set of connected model_ids
        """
        crosslink_data = cls.detect_crosslinks_in_models(model_dir)
        
        connections = {model_id: set([model_id]) for model_id in crosslink_data.keys()}

        model_ids = sorted(crosslink_data.keys())
        
        # Find inter-model connections
        for i, model_a in enumerate(model_ids):
            for model_b in model_ids[i+1:]:
                for resname_a, atom_a, pos_a in crosslink_data[model_a]:
                    for resname_b, atom_b, pos_b in crosslink_data[model_b]:
                        distance = np.linalg.norm(pos_a - pos_b)
                        
                        if distance < cutoff:
                            connections[model_a].add(model_b)
                            connections[model_b].add(model_a)
                            LOG.debug(
                                f"Connection found: Model {model_a} ({resname_a}) <-> "
                                f"Model {model_b} ({resname_b}), distance: {distance:.2f} Å"
                            )
                            # Break after finding first connection between these models
                            break
                    else:
                        continue
                    break
        
        connected_count = len([c for c in connections.values() if len(c) > 1])
        LOG.info(f"Found connections for {connected_count} models")
        
        return connections

    @classmethod
    def split_by_ter_records(cls, pdb_path: Path, output_dir: Path) -> List[Path]:
        """
        Split a fibril PDB into individual models using TER records.
        
        Assumes each triple helix model consists of three chains (A, B, C)
        and ends with a TER record after chain C.
        
        Args:
            pdb_path: Path to fibril PDB file
            output_dir: Directory where extracted models will be saved
            
        Returns:
            List of paths to extracted model files
        """
        # fix_ends: models are separated by the chain-identifier sequence, not by counting TERs.
        # Counting "every 3rd TER = one helix" broke as soon as a chain contained an extra TER (Chimera
        # writes one at every stretched peptide bond, e.g. next to PYD residues): every following model was
        # then shifted. Now: TER records only end a chain block; consecutive blocks with the same chain ID
        # whose residue numbers continue are one chain; a new model starts when the chain ID does not
        # increase (C -> A) or a chain restarts its numbering. Output: one TER per chain.
        LOG.info("  Splitting PDB into triple-helix models (chain-ID sequence; TER only ends a chain block)")

        extracted_files = []
        models = []          # list of models, each a list of chains, each a list of atom lines
        block = []           # atom lines of the current TER/chain block

        def resid(l):
            try:
                return int(l[22:26])
            except ValueError:
                return None

        def add_block(b):
            if not b:
                return
            ch, first = b[0][21], resid(b[0])
            if models and models[-1]:
                prev = models[-1][-1]
                pch, plast = prev[-1][21], resid(prev[-1])
                if ch == pch and first is not None and plast is not None and first == plast + 1:
                    prev.extend(b)           # same chain, numbering continues: split chain, re-join
                    return
                if ch > pch:
                    models[-1].append(b)     # next chain of the same helix
                    return
            models.append([b])               # chain ID did not increase -> new helix

        try:
            with open(pdb_path, 'r') as f:
                for line in f:
                    if line.startswith(('ATOM', 'HETATM', 'ANISOU')):
                        if block and line[21] != block[-1][21]:
                            add_block(block); block = []
                        block.append(line)
                    elif line.startswith('TER'):
                        add_block(block); block = []
                add_block(block)

            short = 0
            for model_num, chains in enumerate(models):
                if len(chains) != 3:
                    short += 1
                    LOG.warning(f"  model {model_num}: {len(chains)} chain(s) "
                                f"({''.join(c[0][21] for c in chains)}) instead of 3 -- fragment at a fibril end?")
                model_file = output_dir / f"{model_num}.pdb"
                with open(model_file, 'w') as f_out:
                    for c in chains:
                        f_out.writelines(c)
                        f_out.write("TER   \n")
                    f_out.write("END\n")
                extracted_files.append(model_file)
                LOG.debug(f"Extracted model {model_num} ({sum(len(c) for c in chains)} atom lines)")

            LOG.info(f"Successfully extracted {len(extracted_files)} models to {output_dir}"
                     + (f" ({short} with != 3 chains)" if short else ""))
            return extracted_files
            
        except Exception as e:
            LOG.error(f"Error splitting PDB by TER records: {e}")
            return []
    
    @classmethod
    def extract_models_by_model_records(cls, pdb_path: Path, output_dir: Path) -> List[Path]:
        """
        Extract individual models from a PDB file using MODEL/ENDMDL records.
        
        Args:
            pdb_path: Path to multi-model PDB file
            output_dir: Directory where extracted models will be saved
            
        Returns:
            List of paths to extracted model files
        """
        LOG.info(f"Extracting models using MODEL/ENDMDL records")
        
        extracted_files = []
        current_model = None
        current_lines = []
        
        try:
            with open(pdb_path, 'r') as f:
                for line in f:
                    if line.startswith('MODEL'):
                        try:
                            current_model = int(line.split()[1])
                            current_lines = []
                        except (IndexError, ValueError):
                            LOG.warning(f"Could not parse MODEL line: {line.strip()}")
                            continue
                    
                    elif line.startswith('ENDMDL'):
                        if current_model is not None and current_lines:
                            model_file = output_dir / f"{current_model}.pdb"
                            with open(model_file, 'w') as f_out:
                                f_out.writelines(current_lines)
                                f_out.write("END\n")
                            
                            extracted_files.append(model_file)
                            LOG.debug(f"Extracted model {current_model} to {model_file.name}")
                        
                        current_model = None
                        current_lines = []
                    
                    elif current_model is not None:
                        if line.startswith(('ATOM', 'HETATM', 'TER', 'ANISOU')):
                            current_lines.append(line)
            
            LOG.info(f"Successfully extracted {len(extracted_files)} models to {output_dir}")
            return extracted_files
            
        except Exception as e:
            LOG.error(f"Error extracting models from PDB: {e}")
            return []
    
    @classmethod
    def extract_models(
        cls, 
        pdb_path: Path, 
        structure_type: str,
        output_dir: Path
    ) -> List[Path]:
        """
        Extract individual models from a PDB file.
        
        Automatically detects whether to use MODEL/ENDMDL records or TER-based
        splitting. Results are saved in a type-specific subdirectory.
        
        Args:
            pdb_path: Path to PDB file
            structure_type: Pre-detected structure type (D/T/M)
            output_dir: Base directory where type-specific subdirectory will be created
            
        Returns:
            List of paths to extracted model files
        """
        # Create type-specific subdirectory
        type_dir = output_dir / structure_type
        type_dir.mkdir(parents=True, exist_ok=True)
        
        # Check for MODEL records
        has_models = cls.has_model_records(pdb_path)
        
        if has_models:
            return cls.extract_models_by_model_records(pdb_path, type_dir)
        else:
            LOG.info("No MODEL records found - using TER-based splitting")
            return cls.split_by_ter_records(pdb_path, type_dir)
    
    @classmethod
    def create_caps_files(cls, model_dir: Path) -> None:
        """
        Create .caps.pdb copies of all model files in a directory.
        
        These files are used by certain downstream processing steps.
        
        Args:
            model_dir: Directory containing model PDB files
        """
        model_files = sorted(model_dir.glob("[0-9]*.pdb"))
        
        for model_file in model_files:
            # Skip if it's already a caps file
            if model_file.stem.endswith('.caps'):
                continue
            
            caps_file = model_file.parent / f"{model_file.stem}.caps.pdb"
            
            try:
                shutil.copy2(model_file, caps_file)
                LOG.debug(f"Created caps file: {caps_file.name}")
            except Exception as e:
                LOG.warning(f"Could not create caps file for {model_file.name}: {e}")
    
    @classmethod
    def prepare_for_topology(
        cls, 
        pdb_path: Path, 
        output_dir: Path
    ) -> Path:
        """
        Prepare a PDB structure for topology generation.
        
        This is the main entry point for topology-only mode. It:
        1. Detects the crosslink type once
        2. Extracts individual models
        3. Creates caps files
        4. Returns the path to the prepared structure directory
        
        Args:
            pdb_path: Path to input PDB file
            output_dir: Directory where type-specific subdirectory will be created
            
        Returns:
            Path to the type-specific directory containing extracted models
        """
        structure_type = cls.detect_structure_type(pdb_path)
        
        extracted_files = cls.extract_models(pdb_path, structure_type, output_dir)
        
        if not extracted_files:
            LOG.error("No models were extracted from the PDB file")
            return output_dir / structure_type
        
        type_dir = output_dir / structure_type
        cls.create_caps_files(type_dir)
        
        LOG.info(f"Prepared {len(extracted_files)} models in {type_dir}")
        
        return type_dir