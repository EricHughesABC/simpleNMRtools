import itertools
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import linear_sum_assignment
import networkx as nx
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from typing import Tuple, Union, List, Dict, Any
from loguru import logger

from core import tolerance
# from config.globals import CH1_CH3_PPM_BOUNDARY
# from config.globals import CH1, CH2, CH3, CH0, QUATERNARY_CARBON

import config.globals as g

from flask import render_template


from rdkit.Chem import Draw

from core.html_from_assignments import NMRProblem, do_intersect
import core.expectedmolecule as expectedmolecule
from core.symmetry_unique_carbons import reconcile_symmetry_with_experimental_counts


def warning_dialog(return_message, title_message, qstarted=True):
    logger.warning(return_message)


def _keep_jason_id(source: pd.DataFrame, columns: list) -> list:
    """Column list plus g.JASON_ID when the source table has it (JASON input).

    Used wherever a working table is cut down to a few named columns, so the
    JEOL universal ID of each peak travels with its row.
    """
    return list(columns) + ([g.JASON_ID] if g.JASON_ID in source.columns else [])


class NMRsolution:
    """
    Represents a solution for NMR experiment data analysis and assignment.

    This class manages the processing, assignment, and validation of NMR experiment data,
    including HSQC, HMBC, COSY, DEPT, and related spectra. It provides methods to initialize,
    process, and assign group information (CH3, CH2, CH1, etc.) to experimental and predicted
    dataframes, and to synchronize and validate assignments for downstream NMR structure elucidation.
    """

    def __init__(self, problemdata_json: NMRProblem):
        """
        Initializes the NMRsolution object with experimental and predicted NMR data.

        Sets up internal dataframes and variables for NMR experiment analysis, checks for required experiments,
        and prepares the solution for further assignment and validation steps.

        Args:
            problemdata_json (NMRProblem): The NMR problem data containing experimental and predicted spectra.
        """
        self.exact_ppm_values = problemdata_json.exact_ppm_values

        self.qtstarted = False

        self.nmrsolution_failed = False
        self.nmrsolution_error_message = "ok"
        self.nmrsolution_error_code = 200

        self.numtimes_HSQC_CH2_set_to_FALSE = 0

        self.problemdata_json = problemdata_json

        self.expts_available = set(problemdata_json.dataframes["chosenSpectra"]["expt"])

        # remove "SKIP" from expts_available
        if "SKIP" in self.expts_available:
            self.expts_available.remove("SKIP")

        if "HSQC" not in self.expts_available:
            self.fail("<p>HSQC experiment not present</p>")
            return

        self.hsqc_df = problemdata_json.dataframes["HSQC"]
        self.hmbc_df = problemdata_json.dataframes["HMBC"]
        self.cosy_df = problemdata_json.dataframes["COSY"]
        self.dept_df = problemdata_json.dataframes["DEPT135"]
        self.ddept_ch3_only_df = problemdata_json.dataframes["DDEPTCH3ONLY"]
        self.hsqc_clipcosy_df = problemdata_json.dataframes["HSQC_CLIPCOSY"]
        self.h1_df = problemdata_json.dataframes["H1_1D"]
        self.pureshift_df = problemdata_json.dataframes["H1_pureshift"]
        self.c13_df = problemdata_json.dataframes["C13_1D"]

        # full, annotated (used_in_solution / exclusion_reason) versions of
        # hmbc/cosy/hsqc_clipcosy/ddept_ch3_only, set once their respective
        # tidy-up stage runs -- default to the raw table so an
        # AttributeError is never possible for a run that exits before
        # that stage
        self.hmbc_all = self.hmbc_df
        self.cosy_all = self.cosy_df
        self.hsqc_clipcosy_all = self.hsqc_clipcosy_df
        self.ddept_ch3_only_all = self.ddept_ch3_only_df

        self.dept135_not_used_to_solve_problem = True

        # if hsqc_df is empty then return
        if self.hsqc_df.empty:
            self.fail("<p>HSQC experiment contains no data</p>")
            return

        self.molstr = problemdata_json.dataframes["molfile"].loc[0, "molfile"]

        self.smilesstr = problemdata_json.dataframes["smiles"].loc[0, "smiles"]
        self.carbonAtomsInfo = problemdata_json.dataframes["carbonAtomsInfo"]
        self.c13predictions = problemdata_json.dataframes["c13predictions"]

        self.expected_molecule = self.create_expected_molecule_from_molfilestring(
            self.molstr,
            self.carbonAtomsInfo,
            self.c13predictions,
            self.problemdata_json.prediction_from_nmrshiftdb2(),
            self.problemdata_json.JEOL_prediction_used(),
        )

        self.solution_error_message = self.expected_molecule.nmrshiftdb_failed_message
        self.solution_error_code = self.expected_molecule.nmrshiftdb_failed_code

        # check if we need to use dept to assign CH2 in hsqc or has the user annotated the CH2 in the hsqc dataframe
        # (negative peaks counted among compound rows only: an artifact-typed negative pick, e.g. an
        # f1 wiggle in a non-edited HSQC, does not make the HSQC multiplicity-edited)
        hsqc_c = self._hsqc_compound_rows()
        if (
            (self.expected_molecule.num_CH2_carbon_atoms > 0)
            and (hsqc_c[hsqc_c.intensity < 0].shape[0] == 0)
            and (self.hsqc_df[self.hsqc_df.Annotation == g.CH2].shape[0] == 0)
        ):

            self.check_hsqc_assign_CH2_from_DEPT135()

        elif (
            (self.expected_molecule.num_CH2_carbon_atoms > 0)
            and (hsqc_c[hsqc_c.intensity < 0].shape[0] == 0)
            and (self.hsqc_df[self.hsqc_df.Annotation == g.CH2].shape[0] > 0)
        ):

            # multiply the intensity and the integral by -1 in the hsqc_df where CH2 is present in the annotation column
            self.hsqc_df.loc[self.hsqc_df.Annotation == g.CH2, g.INTENSITY] = -1.0
            self.hsqc_df.loc[self.hsqc_df.Annotation == g.CH2, g.INTEGRAL] = -1.0

    def initiate_molgraph(self, json_data: dict, G2: nx.Graph) -> None:
        """
        Initializes a molecular graph representation for the current molecule.

        Constructs a NetworkX graph with nodes for each atom and edges for each bond,
        assigning atom properties and chemical shift (ppm) values from provided data.

        Args:
            json_data (dict): JSON data containing calculation method and related information.
            G2 (networkx.Graph): Reference graph with atom properties and ppm values.
        """
        # Create a new NetworkX graph
        molgraph = nx.Graph()

        # We have now set the offset to 0 for all cases, as the previous logic for determining the offset based on the calculation method has been commented out. 
        # This means that the atom indices in G2 will directly correspond to the atom indices in molgraph without any adjustment.
        nodes_offset = 0

        # # if rubteralone remove - 1 from the atom numbers
        # if json_data["MNOVAcalcMethod"]["data"]["0"] == "NMRSHIFTDB2 Predict":
        #     nodes_offset = 0
        # elif json_data["MNOVAcalcMethod"]["data"]["0"] == "JEOL Predict":
        #     nodes_offset = 0
        # else:
        #     nodes_offset = 1
        #     nodes_offset = 0  # EEH 2025-sep-06

        # Add nodes for each atom in the molecule
        for atom in self.expected_molecule.GetAtoms():
            molgraph.add_node(
                atom.GetIdx(),
                symbol=atom.GetSymbol(),
                atom_number=atom.GetAtomicNum(),
                numProtons=atom.GetNumImplicitHs(),
                id0=atom.GetIdx(),
                x=self.expected_molecule.xy3_allatoms[atom.GetIdx()][0],
                y=self.expected_molecule.xy3_allatoms[atom.GetIdx()][1],
            )

        # Add edges for each bond in the molecule
        for bond in self.expected_molecule.GetBonds():
            molgraph.add_edge(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())

        # add the ppm values from the c13predictions in the json data

        # set the 'ppm' attribute for each node in the molgraph to 10000 to begin with
        for node in molgraph.nodes():
            molgraph.nodes[node][g.PPM] = 10000

        for node in molgraph.nodes():

            G2_node = node + nodes_offset

            if G2_node in G2.nodes():
                molgraph.nodes[node][g.PPM] = G2.nodes[G2_node][g.PPM]
                # check if the atmomNumber can be converted to an integer if not dont try
                if isinstance(G2.nodes[G2_node][g.ATOMNUMBER], (float, int)):
                    molgraph.nodes[node][g.ATOMNUMBER] = int(
                        G2.nodes[G2_node][g.ATOMNUMBER]
                    )
                elif isinstance(G2.nodes[G2_node][g.ATOMNUMBER], str):
                    try:
                        molgraph.nodes[node][g.ATOMNUMBER] = int(
                            G2.nodes[G2_node][g.ATOMNUMBER]
                        )
                    except:
                        molgraph.nodes[node][g.ATOMNUMBER] = G2.nodes[G2_node][
                            g.ATOMNUMBER
                        ]
                molgraph.nodes[node]["id"] = int(node)

        self.molgraph = molgraph

    def _has_unresolved(self) -> bool:
        """Return True if any HSQC row still has numProtons == -1 (unassigned)."""
        return self.hsqc[self.hsqc.numProtons == -1].shape[0] > 0

    def assign_CH3_CH2_CH1_overall(self):
        """Assign CH3, CH2, and CH1 groups in the HSQC DataFrame.

        Runs a chain of assignment strategies in priority order, stopping as
        soon as all rows are resolved.  Each step is only executed when there
        are still unassigned rows remaining, and conditional steps are skipped
        when the required experiment data is absent.

        Chain order
        -----------
        1. Annotations       — explicit MNova labels; highest confidence.
        2. DoubleDept        — instrument-measured CH3 flags; skipped when no
                               DoubleDEPT data was submitted.
        3. H1                — 1D proton multiplicities.
        4. ExpectedMolecule  — calculated chemical shift heuristics; last resort.

        Returns
        -------
        tuple
            ("ok", 200) on success or (error_message, 400) on failure.
        """
        chain = [
            (
                "Annotations",
                None,
                self.assign_CH3_CH2_CH1_in_HSQC_using_Assignments,
            ),
            (
                "DoubleDept",
                lambda: not self.ddept_ch3_only_df.empty,
                self.assign_CH3_CH2_CH1_in_HSQC_using_DoubleDept,
            ),
            (
                "H1",
                None,
                self.assign_CH3_CH1_in_HSQC_using_H1,
            ),
            (
                "ExpectedMolecule",
                None,
                self.assign_CH3_CH1_in_HSQC_using_expected_molecule,
            ),
        ]

        # Tracks whether CH3/CH1 was fully resolved by genuine evidence
        # (Annotations and/or DoubleDept) alone, with no reliance on the
        # non-evidence-based H1/ExpectedMolecule shift-heuristic fallbacks.
        # Used by reconcile_symmetry_with_experimental_counts (called later,
        # in initialise_prior_to_carbon_assignment) to decide whether CH3 and
        # CH1 symmetry classes must be pooled together rather than treated
        # independently -- see that method's pool_ch3_ch1 parameter.
        #
        # NOTE: this flag is solution-wide, not per-row. When it's False
        # because SOME peaks needed the heuristic fallback, that does NOT
        # mean every row's CH3/CH1 type is a guess -- rows resolved via
        # Annotations/DoubleDept are still genuine evidence. The per-row
        # "evidence_based" column (set below and in the Annotations/
        # DoubleDept steps) tracks that distinction and is what protects
        # individual annotated rows from being pooled together with
        # heuristic-derived ones during atom-index matching -- see
        # attempt_assignment_CH3_CH2_CH1_to_C13_table.
        self.ch3_ch1_evidence_based = True
        if "evidence_based" not in self.hsqc.columns:
            self.hsqc["evidence_based"] = False

        for name, guard, method in chain:
            if not self._has_unresolved():
                logger.info(f"CH3/CH2/CH1 assignment complete after \'{name}\' step")
                return "ok", g.GOODREQUEST
            if name == "ExpectedMolecule":  # NOTE: see question about the "H1" step
                self.ch3_ch1_evidence_based = False
            if guard is None or guard():
                logger.debug(f"CH3/CH2/CH1 chain: running \'{name}\'")
                method()

        if self._has_unresolved():
            self.fail("CH3/CH2/CH1 assignment failed: unresolved numProtons remain")

        if self.nmrsolution_failed:
            logger.error(self.nmrsolution_error_message)
            return self.nmrsolution_error_message, 400

        logger.info("CH3/CH2/CH1 assignment complete")
        return "ok", g.GOODREQUEST

    def _reconcile_molecule_symmetry(self):
        """
        Compare predicted (topological) carbon symmetry classes against real
        experimental per-type peak counts -- read from self.c13's already
        finalized CH0/CH1/CH2/CH3 flags (set earlier by
        assign_CH3_CH2_CH1_overall / transfer_hsqc_info_to_c13, i.e. by HSQC/
        DEPT sign and/or a genuine CH3-only experiment or user annotation --
        never inferred from ppm values here). Loosens (fully un-merges) any
        carbon type where experimental shows more distinct peaks than the
        topology-only prediction allows for.

        CH3 and CH1 are compared and loosened as ONE pooled group whenever
        CH3/CH1 wasn't resolved by genuine evidence (Annotations/DoubleDept)
        -- see self.ch3_ch1_evidence_based, set in assign_CH3_CH2_CH1_overall.
        Pooling defaults to True (the conservative choice) if that attribute
        is missing for any reason.

        If any loosening occurs, expected_molecule.sym_molprops_df (and every
        derived num_sym_* attribute) is refreshed in place, so all existing
        code elsewhere that reads them automatically sees the reconciled
        counts -- nothing else needs to change. If a type's experimental
        count still exceeds what full desymmetrization can provide, that is
        a genuine mismatch and is left for the existing downstream
        count-mismatch handling (the error-table path) to catch, unchanged.
        """
        c13 = self.c13
        experimental_counts = {
            "C (quaternary)": c13[c13.CH0].shape[0],
            "CH2": c13[c13.CH2].shape[0],
            "CH": c13[c13.CH1].shape[0],
            "CH3": c13[c13.CH3].shape[0],
        }
        pool_ch3_ch1 = not getattr(self, "ch3_ch1_evidence_based", False)

        new_classes, log = reconcile_symmetry_with_experimental_counts(
            self.expected_molecule.mol,
            self.expected_molecule.carbon_classes,
            experimental_counts,
            pool_ch3_ch1=pool_ch3_ch1,
        )

        if log:
            logger.info(f"Symmetry reconciliation loosened classes: {log}")
            self.expected_molecule.refresh_sym_molprops_df(new_classes)
            self.expected_molecule.carbon_classes = new_classes
        else:
            logger.debug("Symmetry reconciliation: no loosening needed")

    def initialise_prior_to_carbon_assignment(self):
        """
        Prepares and aligns carbon-13 (C13) and molecular property dataframes for assignment.

        This function sorts and matches experimental and predicted C13 data, determines the appropriate
        molecular property dataframe to use, and handles mismatches by generating an error table if necessary.

        Returns:
            tuple: ("ok", 200) if assignment is successful, or (rendered_html, 400) if an error occurs.
        """
        self._reconcile_molecule_symmetry()

        self.c13 = self.c13.sort_values(g.PPM, ascending=False, ignore_index=True)
        c13 = self.c13

        self.all_molprops_df = self.expected_molecule.molprops_df.sort_values(
            g.PPM, ascending=False, ignore_index=True
        ).copy()
        self.sym_molprops_df = self.expected_molecule.sym_molprops_df.sort_values(
            g.PPM, ascending=False, ignore_index=True
        ).copy()

        error_msg = ""
        if len(c13) == len(self.all_molprops_df):
            error_msg = "<p>c13 and all_molprops_df are the same length</p>"
            self.molprops_df = self.all_molprops_df

        elif len(c13) <= len(self.sym_molprops_df):
            # NOTE: was `==`. Reconciliation (self._reconcile_molecule_symmetry,
            # called above) intentionally opens a class-group all the way to
            # its full physical atom count once ANY deficit is found for that
            # type, rather than the exact minimal count needed -- so
            # sym_molprops_df can legitimately end up larger than len(c13)
            # even when reconciliation worked correctly. `<=` accepts this;
            # the old `==` would send every over-provisioned case straight to
            # all_molprops_df below instead, silently discarding the reconciled
            # (block-consistent) representative selection entirely.
            error_msg = error_msg + "<p>c13 fits within sym_molprops_df</p>"
            self.molprops_df = self.sym_molprops_df

        elif (len(c13) < len(self.all_molprops_df)) and (
            len(c13) > len(self.sym_molprops_df)
        ):
            self.molprops_df = self.all_molprops_df

        elif len(c13) <= len(self.all_molprops_df[~self.all_molprops_df.CH0]) or len(
            c13
        ) <= len(self.sym_molprops_df[~self.sym_molprops_df.CH0]):
            self.molprops_df = self.all_molprops_df

        elif len(c13) < len(self.all_molprops_df):
            self.molprops_df = self.all_molprops_df

        elif len(c13) > len(self.all_molprops_df):
            # No simple solution right now so create tables to show the differences
            # and return it as a html page
            rtn_html = self._build_ch_mismatch_report(c13, self.all_molprops_df)
            return rtn_html, g.BADREQUEST

        return "ok", g.GOODREQUEST

    def update_assignments_expt_dataframes(self):
        """
        Updates experimental NMR dataframes by synchronizing values from the C13 reference dataframe.

        Copies C13-related values into various experiment dataframes,
        augments the H1 dataframe with atom and coordinate information from HSQC, assigns J-coupling information,
        and resets specific columns for further analysis.
        """
        self.hmbc = copy_over_values_c13_all_to_hetero2D(self.hmbc, self.c13)
        self.hsqc = copy_over_values_c13_all_to_hetero2D(self.hsqc, self.c13)
        self.cosy = copy_over_values_c13_all_to_homo2D(self.cosy, self.c13)
        self.hsqc_clipcosy = copy_over_values_c13_all_to_hetero2D(
            self.hsqc_clipcosy, self.c13
        )
        self.ddept_ch3_only = copy_over_values_c13_all_to_hetero2D(
            self.ddept_ch3_only, self.c13
        )

        # add atom_idx, atomNumber, x and y columns to h1 dataframe using hsqc dataframe

        for idx, row in self.h1.iterrows():
            f2_ppm = row[g.PPM]
            hsqc_row = self.hsqc[self.hsqc[g.F2_PPM] == f2_ppm]
            if len(hsqc_row) == 0:
                continue
            self.h1.at[idx, g.ATOMIDX] = hsqc_row[g.F2_ATOMIDX].values[0]
            self.h1.at[idx, g.SYM_ATOMIDX] = hsqc_row[g.F2_SYM_ATOMIDX].values[0]
            self.h1.at[idx, g.ATOMNUMBER] = hsqc_row[g.F2_ATOMNUMBER].values[0]
            self.h1.at[idx, g.SYM_ATOMNUMBER] = hsqc_row[g.F2_SYM_ATOMNUMBER].values[0]
            self.h1.at[idx, g.X] = hsqc_row[g.F2_X].values[0]
            self.h1.at[idx, g.Y] = hsqc_row[g.F2_Y].values[0]

        self.hsqc = assign_jcouplings(self.hsqc, self.h1)
        self.c13 = assign_jcouplings_to_c13(self.c13, self.hsqc)

        self.h1[g.F1_PPM] = self.h1[g.PPM]
        self.c13[g.F1_PPM] = self.c13[g.PPM]
        self.c13["iupacLabel"] = ""

    def _match_CHn_group(self, df_CHn, c13_CHn):
        """Match c13_CHn rows to df_CHn candidates by closest ppm, writing
        atom-index fields into self.c13 in place.

        Handles the two "solvable" cases: equal counts (optimal Hungarian
        assignment) and fewer c13 rows than candidates (greedy nearest-ppm
        match, consuming candidates so none is used twice). Raises
        ValueError if there are more c13 rows than candidates -- callers
        that can't guarantee this in advance should catch it and fall back
        to the existing error-table path.

        Returns
        -------
        list
            The ATOMIDX values consumed from df_CHn, so a caller matching
            multiple groups against a shared candidate pool can exclude
            them from subsequent matches.
        """
        c13 = self.c13
        consumed_atomidx = []

        if c13_CHn.empty:
            return consumed_atomidx

        if len(c13_CHn) > len(df_CHn):
            raise ValueError("more c13 rows than candidate atoms")

        if len(c13_CHn) == len(df_CHn):
            distance_matrix = np.abs(
                df_CHn[g.PPM].values[:, np.newaxis] - c13_CHn[g.PPM].values
            )
            row_ind, col_ind = linear_sum_assignment(distance_matrix)
            matches = [
                (df_CHn.index[i], c13_CHn.index[j])
                for i, j in zip(row_ind, col_ind)
            ]
            for df_idx, c13_idx in matches:
                c13.at[c13_idx, g.ATOMIDX] = df_CHn.at[df_idx, g.ATOMIDX]
                c13.at[c13_idx, g.SYM_ATOMIDX] = df_CHn.at[df_idx, g.SYM_ATOMIDX]
                c13.at[c13_idx, g.ATOMNUMBER] = df_CHn.at[df_idx, g.ATOMNUMBER]
                c13.at[c13_idx, g.SYM_ATOMNUMBER] = df_CHn.at[
                    df_idx, g.SYM_ATOMNUMBER
                ]
                c13.at[c13_idx, g.X] = df_CHn.at[df_idx, g.X]
                c13.at[c13_idx, g.Y] = df_CHn.at[df_idx, g.Y]
                c13.at[c13_idx, g.PPM_CALCULATED] = df_CHn.at[df_idx, g.PPM]
                consumed_atomidx.append(df_CHn.at[df_idx, g.ATOMIDX])
        else:
            nunique_ppm = df_CHn[g.PPM].nunique()
            working_df_CHn = df_CHn
            if len(c13_CHn) == nunique_ppm:
                working_df_CHn = working_df_CHn.drop_duplicates(subset=[g.PPM])
            for idx, row in c13_CHn.iterrows():
                ppm = row[g.PPM]
                mol_row = working_df_CHn.iloc[
                    (working_df_CHn[g.PPM] - ppm).abs().argsort()[:1]
                ]
                if len(mol_row) == 0:
                    continue
                c13.at[idx, g.ATOMIDX] = mol_row[g.ATOMIDX].values[0]
                c13.at[idx, g.SYM_ATOMIDX] = mol_row[g.SYM_ATOMIDX].values[0]
                c13.at[idx, g.ATOMNUMBER] = mol_row[g.ATOMNUMBER].values[0]
                c13.at[idx, g.SYM_ATOMNUMBER] = mol_row[g.SYM_ATOMNUMBER].values[0]
                c13.at[idx, g.X] = mol_row[g.X].values[0]
                c13.at[idx, g.Y] = mol_row[g.Y].values[0]
                c13.at[idx, "ppm_calculated"] = mol_row[g.PPM].values[0]
                consumed_atomidx.append(mol_row[g.ATOMIDX].values[0])
                working_df_CHn = working_df_CHn.drop(mol_row.index)

        return consumed_atomidx

    def _correlated_protons_for_report(self, ppm: float, chn_str: str) -> str:
        """
        Return a display string of proton ppm(s) associated with an
        experimental carbon at the given ppm, for the CH-count mismatch
        error report -- so the corresponding 2D crosspeak(s) can be found
        quickly in the raw HMBC/HSQC data and, if wrong, removed.

        Protonated carbons (CH1/CH2/CH3) have one directly-attached HSQC
        proton. Quaternary carbons (CH0) have no attached proton by
        definition -- instead every HMBC-correlating proton is listed
        (there can be several), since any one of them might be the peak
        that needs spotting and removing.
        """
        tol = self.problemdata_json.carbonSeparation
        if chn_str == g.CH0:
            source = self.hmbc
        else:
            source = self.hsqc
        matches = source[
            source[g.F1_PPM].apply(lambda c: self.within_tolerance(c, ppm, tol))
        ]
        protons = sorted(matches[g.F2_PPM].unique().tolist())
        return ", ".join(f"{p:.4f}" for p in protons)

    def _build_ch_mismatch_report(
        self, c13: pd.DataFrame, molprops_df: pd.DataFrame
    ) -> str:
        """
        Build the HTML mismatch report (error_table.html) comparing
        experimental c13 CHn counts against the predicted molprops_df CHn
        counts, one tab per CHn group, each row annotated with its
        associated proton ppm(s) (see _correlated_protons_for_report) so
        the corresponding 2D crosspeak(s) can be found quickly.

        Shared by every place in this file that detects a genuine CH-count
        mismatch and needs to stop and report it -- kept as one function so
        the two report variants can't drift apart, as they briefly did
        during development of this feature.
        """
        c13_df_list = []
        for CHn_str in [g.CH0, g.CH1, g.CH2, g.CH3]:
            df1_C13 = c13[c13[CHn_str]][
                [g.PPM, g.NUMPROTONS, g.CH0, g.CH1, g.CH2, g.CH3]
            ].copy()
            # attached/correlating proton ppm(s) -- computed from the
            # numeric ppm column before it gets string-formatted below
            df1_C13[g.H1_PPM] = df1_C13[g.PPM].apply(
                lambda ppm: self._correlated_protons_for_report(ppm, CHn_str)
            )
            # replace True with 1 and False with 0
            df1_C13[[g.CH0, g.CH1, g.CH2, g.CH3]] = (
                df1_C13[[g.CH0, g.CH1, g.CH2, g.CH3]].astype(int)
            )
            # set ppm value to a string with 2 decimal places
            df1_C13[g.PPM] = df1_C13[g.PPM].map("{:.2f}".format)
            df1_C13 = df1_C13[
                [g.PPM, g.H1_PPM, g.NUMPROTONS, g.CH0, g.CH1, g.CH2, g.CH3]
            ]
            c13_df_list.append(df1_C13.values.tolist())

            molprops_df1 = molprops_df[molprops_df[CHn_str]][
                [g.PPM, g.NUMPROTONS, g.CH0, g.CH1, g.CH2, g.CH3]
            ].copy()
            # no experimentally-measured proton exists for a predicted/
            # calculated row -- left blank rather than guessed, but the
            # column is still present so it lines up with the experimental
            # table alongside it
            molprops_df1[g.H1_PPM] = ""
            # replace True with 1 and False with 0
            molprops_df1[[g.CH0, g.CH1, g.CH2, g.CH3]] = (
                molprops_df1[[g.CH0, g.CH1, g.CH2, g.CH3]].astype(int)
            )
            molprops_df1 = molprops_df1[
                [g.PPM, g.H1_PPM, g.NUMPROTONS, g.CH0, g.CH1, g.CH2, g.CH3]
            ]
            c13_df_list.append(molprops_df1.values.tolist())

        tab_headings = [g.CH0, g.CH1, g.CH2, g.CH3]

        logger.debug(f"C13 mismatch table: {c13_df_list}")

        return render_template(
            "error_table.html",
            colHeadings=[
                g.PPM, g.H1_PPM, g.NUMPROTONS, g.CH0, g.CH1, g.CH2, g.CH3
            ],
            df_data=c13_df_list,
            tab_headings=tab_headings,
        )

    def _apply_previous_atom_assignments(self, c13, previous_positions, consumed_atomidx, consumed_c13_idx, tolerance=1e-3):
        """Force experimental peaks back onto the same fixed atom slot they
        were assigned to in a previous iteration's exported HTML.

        ``previous_positions`` is ``{atomNumber: ppm}`` -- see
        ``app.pipelines.prediction_pipeline._previous_atom_assignments_lookup``.
        This mirrors, server-side, exactly what dragging a node onto another
        and clicking "Update" does client-side (``updateMovedAtoms``/
        ``commitMoves`` in templates/partials/js/moves.js): the destination
        slot's atomNumber/x/y/ppm_calculated are untouched -- only the
        experimental ppm (and its associated H1/jCoupling data, handled
        elsewhere once atom_idx is set) moves onto it.

        Only called when the user has opted in to reusing previous
        positions -- so a match here always takes priority over what the
        Hungarian/nearest-ppm matching below would otherwise pick (updates
        ``consumed_atomidx``/``consumed_c13_idx`` so it leaves these rows
        alone). Matching requires the same numProtons (CH-type) as a basic
        sanity check; a peak whose CH-type classification has genuinely
        changed since the previous export is left for the normal matching
        instead of being force-fit onto a slot it may no longer belong to.

        Mutates ``c13``, ``consumed_atomidx`` and ``consumed_c13_idx`` in
        place. Simulated annealing (if it subsequently runs) is free to
        reassign these rows again -- no pinning against SA is done here.
        """
        if not previous_positions:
            return

        molprops_df = self.molprops_df
        # Map atomNumber (normalized to str) -> the row's own DataFrame
        # index, via a vectorized column op -- not iterrows()/a single-row
        # .loc[]/.iloc[] lookup, either of which would materialize the row
        # as a pandas Series and upcast it to one common dtype when other
        # columns in that row are floats (atomNumber 37 silently becomes
        # 37.0), breaking string-key matching against previous_positions
        # (clean ints/strings from JSON). Every field read below uses
        # .at[row_idx, col] instead, which reads a single scalar straight
        # from its own column's dtype -- no row-level upcast possible.
        atomnumber_str = molprops_df[g.ATOMNUMBER].astype(str)
        index_by_atomnumber = dict(zip(atomnumber_str, molprops_df.index))

        for atom_number, prev_ppm in previous_positions.items():
            key = str(atom_number)
            if key not in index_by_atomnumber:
                continue

            row_idx = index_by_atomnumber[key]
            atom_idx = molprops_df.at[row_idx, g.ATOMIDX]
            if atom_idx in consumed_atomidx:
                continue  # slot already spoken for this run

            candidates = c13[
                (~c13.index.isin(consumed_c13_idx))
                & (c13[g.NUMPROTONS] == molprops_df.at[row_idx, g.NUMPROTONS])
                & ((c13[g.PPM] - prev_ppm).abs() <= tolerance)
            ]
            if candidates.empty:
                continue

            c13_idx = candidates.index[0]

            c13.at[c13_idx, g.ATOMIDX] = molprops_df.at[row_idx, g.ATOMIDX]
            c13.at[c13_idx, g.SYM_ATOMIDX] = molprops_df.at[row_idx, g.SYM_ATOMIDX]
            c13.at[c13_idx, g.ATOMNUMBER] = molprops_df.at[row_idx, g.ATOMNUMBER]
            c13.at[c13_idx, g.SYM_ATOMNUMBER] = molprops_df.at[row_idx, g.SYM_ATOMNUMBER]
            c13.at[c13_idx, g.X] = molprops_df.at[row_idx, g.X]
            c13.at[c13_idx, g.Y] = molprops_df.at[row_idx, g.Y]
            c13.at[c13_idx, g.PPM_CALCULATED] = molprops_df.at[row_idx, g.PPM]

            consumed_atomidx.add(atom_idx)
            consumed_c13_idx.add(c13_idx)

        if consumed_c13_idx:
            logger.info(
                f"attempt_assignment_CH3_CH2_CH1_to_C13_table: restored "
                f"{len(consumed_c13_idx)} previous atom assignment(s)"
            )

    def attempt_assignment_CH3_CH2_CH1_to_C13_table(self, previous_positions=None):
        """
        Attempts to assign CH3, CH2, CH1, and CH0 groups from the molecular properties DataFrame
        (`molprops_df`) to the C13 table (`c13`) based on the number of protons and chemical shift (ppm)
        values. The function iterates over each group type, matches rows between the two tables using
        optimal assignment (Hungarian algorithm) or nearest-neighbor matching, and updates the C13 table
        with corresponding atom indices and properties. If the assignment cannot be completed due to
        mismatched row counts, an error table is rendered for debugging.

        ``previous_positions`` (optional ``{atomNumber: ppm}``): when the
        user has opted to reuse a previous iteration's positions, matching
        experimental peaks are force-assigned back onto the same atom slot
        ahead of everything below -- see ``_apply_previous_atom_assignments``.

        Returns:
            tuple: ("ok", 200) if assignment is successful, or (rendered_html, 400) if an error occurs.
        """

        c13 = self.c13

        # Rows pre-decided ahead of the group matching below: evidence-based
        # CH3/CH1 rows (existing behaviour) plus, if the user opted in,
        # rows restored from a previous iteration's export (new -- always
        # takes precedence, applied first).
        consumed_atomidx = set()
        consumed_c13_idx = set()

        self._apply_previous_atom_assignments(
            c13, previous_positions, consumed_atomidx, consumed_c13_idx
        )

        # Group definitions are normally four independent CHn buckets. But if
        # CH3/CH1 needed pooling during symmetry reconciliation (no genuine
        # evidence -- Annotations/DoubleDept -- to tell them apart; see
        # self.ch3_ch1_evidence_based / _reconcile_molecule_symmetry), the
        # *experimental* CH3-vs-CH1 split itself is only as reliable as the
        # earlier best-guess heuristic that produced it. Matching CH3 and CH1
        # as two separate buckets in that case can silently strand real,
        # correctly-opened molprops_df positions on "the wrong side" of that
        # guess, with no experimental row available to fill them. Pooling
        # them into one combined group here -- matched together via the same
        # Hungarian/nearest-match logic below -- avoids that.
        pool_ch3_ch1 = not getattr(self, "ch3_ch1_evidence_based", False)

        # pool_ch3_ch1 is solution-wide: it goes True the moment ANY peak
        # needed the ExpectedMolecule shift-heuristic fallback, even if
        # OTHER peaks were resolved with full confidence via an explicit
        # mnova Annotation (or DoubleDept). Those individually-resolved rows
        # must never be thrown into the pooled CH3-or-CH1 match -- doing so
        # can silently reattach a user-annotated CH1 peak to the molecule's
        # real CH3 atom position (and vice versa), even though its own
        # numProtons/CH1 flag stays correct. So: match evidence-based CH3
        # and CH1 rows strictly, within their own exact type, first -- and
        # remove the atoms/rows they consume from the pool before any
        # pooled matching happens for the remaining (non-evidence) rows.
        if pool_ch3_ch1 and "evidence_based" in c13.columns:
            for exact_label, mask_fn, nProtons in (
                (g.CH3, lambda df: df[g.CH3], 3),
                (g.CH1, lambda df: df[g.CH1], 1),
            ):
                evidence_c13 = c13[
                    (c13[g.NUMPROTONS] == nProtons)
                    & (c13["evidence_based"])
                    & (~c13.index.isin(consumed_c13_idx))
                ]
                if evidence_c13.empty:
                    continue
                df_exact = self.molprops_df[
                    mask_fn(self.molprops_df)
                    & (~self.molprops_df[g.ATOMIDX].isin(consumed_atomidx))
                ]
                try:
                    newly_consumed = self._match_CHn_group(df_exact, evidence_c13)
                except ValueError:
                    logger.warning(
                        f"{exact_label}: more evidence-based experimental "
                        f"peaks than candidate atoms of that exact type -- "
                        f"leaving unmatched for the pooled/error-table path"
                    )
                    continue
                consumed_atomidx.update(newly_consumed)
                consumed_c13_idx.update(evidence_c13.index)
                logger.debug(
                    f"{exact_label}: matched {len(evidence_c13)} "
                    f"evidence-based row(s) strictly, ahead of CH3/CH1 pooling"
                )

        if pool_ch3_ch1:
            groups = [
                (g.CH3plusCH1, lambda df: (df[g.CH3] | df[g.CH1]), [3, 1]),
                (g.CH2, lambda df: df[g.CH2], [2]),
                (g.CH0, lambda df: df[g.CH0], [0]),
            ]
        else:
            groups = [
                (g.CH3, lambda df: df[g.CH3], [3]),
                (g.CH2, lambda df: df[g.CH2], [2]),
                (g.CH1, lambda df: df[g.CH1], [1]),
                (g.CH0, lambda df: df[g.CH0], [0]),
            ]

        for CHn, mask_fn, nProtons_list in groups:

            # consumed_atomidx/consumed_c13_idx exclusion now applies to
            # every group uniformly (previously only CH3plusCH1 excluded
            # them, since only the evidence-based pass populated them; now
            # the previous-positions pass above can populate them ahead of
            # any group, CH0 included).
            df_CHn = self.molprops_df[
                mask_fn(self.molprops_df)
                & (~self.molprops_df[g.ATOMIDX].isin(consumed_atomidx))
            ]
            c13_CHn = c13[
                c13[g.NUMPROTONS].isin(nProtons_list)
                & (~c13.index.isin(consumed_c13_idx))
            ]

            if c13_CHn.empty:
                logger.debug(f"{CHn}: no experimental peaks, skipping")
                continue

            if len(c13_CHn) == len(df_CHn):
                # order dataframes based on ppm column

                # Compute the pairwise distance matrix
                distance_matrix = np.abs(
                    df_CHn[g.PPM].values[:, np.newaxis] - c13_CHn[g.PPM].values
                )

                # Find optimal assignment
                row_ind, col_ind = linear_sum_assignment(distance_matrix)

                # Extract matched pairs of indices and total minimum distance
                matches = [
                    (df_CHn.index[i], c13_CHn.index[j])
                    for i, j in zip(row_ind, col_ind)
                ]
                total_distance = distance_matrix[row_ind, col_ind].sum()

                for df_idx, c13_idx in matches:
                    c13.at[c13_idx, g.ATOMIDX] = df_CHn.at[df_idx, g.ATOMIDX]
                    c13.at[c13_idx, g.SYM_ATOMIDX] = df_CHn.at[df_idx, g.SYM_ATOMIDX]
                    c13.at[c13_idx, g.ATOMNUMBER] = df_CHn.at[df_idx, g.ATOMNUMBER]
                    c13.at[c13_idx, g.SYM_ATOMNUMBER] = df_CHn.at[
                        df_idx, g.SYM_ATOMNUMBER
                    ]
                    c13.at[c13_idx, g.X] = df_CHn.at[df_idx, g.X]
                    c13.at[c13_idx, g.Y] = df_CHn.at[df_idx, g.Y]
                    c13.at[c13_idx, g.PPM_CALCULATED] = df_CHn.at[df_idx, g.PPM]

            elif len(c13_CHn) < len(df_CHn):
                # attempt to match the c13 rows individually to the molprops_df rows
                # based on the ppm values

                # calculate the number of unique ppm values in df_CHn
                nunique_ppm = df_CHn[g.PPM].nunique()

                if len(c13_CHn) == nunique_ppm:
                    # drop duplicates from df_CHn based on ppm
                    df_CHn = df_CHn.drop_duplicates(subset=[g.PPM])

                for idx, row in c13_CHn.iterrows():
                    ppm = row[g.PPM]

                    # find closet ppm value in df_CHn to ppm
                    mol_row = df_CHn.iloc[(df_CHn[g.PPM] - ppm).abs().argsort()[:1]]
                    if len(mol_row) == 0:
                        continue
                    c13.at[idx, g.ATOMIDX] = mol_row[g.ATOMIDX].values[0]
                    c13.at[idx, g.SYM_ATOMIDX] = mol_row[g.SYM_ATOMIDX].values[0]
                    c13.at[idx, g.ATOMNUMBER] = mol_row[g.ATOMNUMBER].values[0]
                    c13.at[idx, g.SYM_ATOMNUMBER] = mol_row[g.SYM_ATOMNUMBER].values[0]
                    c13.at[idx, g.X] = mol_row[g.X].values[0]
                    c13.at[idx, g.Y] = mol_row[g.Y].values[0]

                    c13.at[idx, "ppm_calculated"] = mol_row[g.PPM].values[0]

                    # remove the row from df_CHn
                    df_CHn = df_CHn.drop(mol_row.index)

            else:
                rtn_html = self._build_ch_mismatch_report(c13, self.molprops_df)
                return rtn_html, g.BADREQUEST

        return "ok", g.GOODREQUEST

    def _hsqc_compound_rows(self):
        """HSQC rows typed compound (or untyped), as used by check_hsqc_df_not_empty."""
        df = self.hsqc_df
        if g.SIGNALTYPE not in df.columns:
            return df
        st_ = df[g.SIGNALTYPE]
        return df[(st_ == g.COMPOUND) | (st_ == 0) | (st_ == "")]

    def check_hsqc_assign_CH2_from_DEPT135(self):
        """
        Assigns CH2 group intensities in the HSQC dataframe using DEPT135 experiment data.

        This function checks for the presence of CH2 carbons and updates the HSQC dataframe
        by setting the intensity of CH2 signals to negative values based on DEPT135 results.
        It handles both diastereotopic and non-diastereotopic CH2 cases and sets error messages
        if the data is inconsistent or missing.
        """
        mol = self.expected_molecule
        hsqc_c = self._hsqc_compound_rows()

        # check if mol has CH2 in dataframe then does hsqc have some negative intensities
        if (
            (mol.num_CH2_carbon_atoms > 0)
            and (hsqc_c[hsqc_c.intensity < 0].shape[0] == 0)
            and
            # the number of entries in the hsqc_df with intensity > 0 is greater than the number of CH3CH1 entries in the mol
            (
                hsqc_c[hsqc_c.intensity > 0].shape[0]
                > (mol.num_CH1_carbon_atoms + mol.num_CH3_carbon_atoms)
            )
        ):

            # compound DEPT peaks only (as for the 13C and HSQC): split lines, noise and
            # impurities typed by Mnova or by the peak refinement must not count as carbons
            if g.SIGNALTYPE in self.dept_df.columns:
                st_ = self.dept_df[g.SIGNALTYPE]
                self.dept_df = self.dept_df[(st_ == g.COMPOUND) | (st_ == 0) | (st_ == "")].copy()

            if len(self.dept_df) == 0:
                self.fail("<p>HSQC needs a multiplicity-edited experiment: no DEPT data found</p>")
                return

            # set intensity of CH2 values in hsqc to negative by using dept values
            dept_CH2 = self.dept_df[self.dept_df.intensity < 0].copy()
            dept_CH3CH1 = self.dept_df[self.dept_df.intensity > 0].copy()

            if len(dept_CH2) == 0:
                self.fail("<p>HSQC needs a multiplicity-edited experiment: no DEPT CH2 data found</p>")
                return

            if len(dept_CH2) != mol.num_CH2_carbon_atoms:
                self.fail("<p>HSQC/DEPT CH2 count does not match expected number of CH2 carbon atoms</p>")
                return

            # check if the number of dept rows equals the number of protonated carbons in molprops_df
            if (len(self.dept_df) > mol.num_carbon_atoms_with_protons) or (
                len(self.dept_df) < mol.num_sym_carbon_atoms_with_protons
            ):
                self.fail("<p>DEPT peak count does not match the number of protonated carbons in the molecule — please check the DEPT data</p>")
                return

            # sort dept_CH2 by ppm in descending order
            dept_CH2 = dept_CH2.sort_values(by=[g.PPM], ascending=False).reset_index(
                drop=True
            )

            # sort hsqc by f1_ppm in descending order
            self.hsqc_df = self.hsqc_df.sort_values(
                by=[g.F1_PPM], ascending=False
            ).reset_index(drop=True)

            hsqc_ppm_values = self.hsqc_df[g.F1_PPM].tolist()

            # check if the number of hsqc values is equal to the number of carbons in molprops_df with protons attached
            if len(hsqc_ppm_values) > mol.num_carbon_atoms_with_protons:
                # we have  diasterotopic CH2 carbons ie one proton ppm value for each carbon
                pass

            elif len(hsqc_ppm_values) == len(
                mol.sym_molprops_df[~mol.sym_molprops_df.CH0]
            ):
                # no diasterotopic CH2 carbons
                pass

            # check if the number of hsqc rows equals the number of dept rows
            # if yes no distasterotopic CH2 carbons, therefore each CH2 carbon has only one proton group

            if hsqc_c.shape[0] == self.dept_df.shape[0]:
                # loop through dept_CH2, find closest ppm value in hsqc and set the intensity to negative
                tol = self.problemdata_json.carbonSeparation
                for v1 in dept_CH2[g.PPM]:

                    hsqc = self.hsqc_df[self.hsqc_df.intensity > 0]

                    # find the index of closest ppm value in hsqc
                    idx = hsqc[g.F1_PPM].sub(v1).abs().idxmin()
                    # set the intensity of the idx loc in self.hsqc_df to -1
                    self.hsqc_df.loc[idx, g.INTENSITY] = -1.0

            elif hsqc_c.shape[0] > self.dept_df.shape[0]:
                # loop through dept_CH2, find closest ppm value in hsqc and set the intensity to negative
                # tol = 0.0025  # CARBONSEPARATION
                tol = self.problemdata_json.carbonSeparation
                for v1 in dept_CH2[g.PPM]:

                    self.hsqc_df["prob"] = self.hsqc_df.apply(
                        lambda x: stats.norm(v1, tol).pdf(x[g.F1_PPM]), axis=1
                    )
                    # set the intensity to -1 for all prob values greater than 0.0
                    self.hsqc_df.loc[self.hsqc_df["prob"] > 0.0, g.INTENSITY] = -1.0
                    self.hsqc_df["prob"] = 0.0

            self.dept135_not_used_to_solve_problem = False

    def find_and_group_CH2s(
        self, df1: pd.DataFrame
    ) -> tuple[list[list[int]], list[list[float]]]:
        """
        Groups CH2 resonances in the provided DataFrame based on their chemical shift proximity.

        This function identifies CH2 signals and clusters them into groups where each group contains
        resonances close to each other in ppm, using a probability distribution threshold.
        It returns the indices and values of these grouped CH2 resonances.

        Args:
            df1 (pd.DataFrame): DataFrame containing NMR resonance data
                                with a 'CH2' boolean column and 'f1_ppm' values.

        Returns:
            tuple: (unique_idxs, unique_ch2s) where unique_idxs is a list of lists of indices for each group,
                                              and unique_ch2s is a list of lists of grouped ppm values.
        """
        # get a list of the CH2 resonances
        ch2_vals = df1[df1.CH2].f1_ppm.tolist()
        ch2_idx_vals = df1[df1.CH2].index.tolist()

        unique_ch2s = []
        unique_idxs = []

        # start with first CH2 value in the list, group every other value
        # within tolerance of it, repeat on what's left until empty
        while len(ch2_vals):
            # choose first from the list
            p0 = ch2_vals[0]
            # find list of hmbc values that are similar to the first in the list
            similar_ch2s = [
                p
                for p in ch2_vals
                if self.within_tolerance(p, p0, self.problemdata_json.carbonSeparation)
            ]
            similar_idxs = [
                i
                for i, p in zip(ch2_idx_vals, ch2_vals)
                if self.within_tolerance(p, p0, self.problemdata_json.carbonSeparation)
            ]
            # if the length of the list is > 2 then we need to keep only the two closest values
            if len(similar_ch2s) > 2:
                # find the two closest values to the first value
                closest = np.argsort(np.abs(np.array(similar_ch2s) - p0))[:2]
                similar_ch2s = [similar_ch2s[i] for i in closest]
                similar_idxs = [similar_idxs[i] for i in closest]
            # save the list
            unique_ch2s.append(similar_ch2s)
            unique_idxs.append(similar_idxs)

            # keep only hmbc values that were not similar
            ch2_idx_vals = [
                i
                for i, p in zip(ch2_idx_vals, ch2_vals)
                if not self.within_tolerance(p, p0, self.problemdata_json.carbonSeparation)
            ]
            ch2_vals = [
                p
                for p in ch2_vals
                if not self.within_tolerance(p, p0, self.problemdata_json.carbonSeparation)
            ]

        return unique_idxs, unique_ch2s

    def create_svg_string(
        self,
        mol,
        molWidth: int = 1000,
        molHeight: int = 600,
        svgWidth: int = 1200,
        svgHeight: int = 700,
    ) -> tuple[str, dict[int, tuple[float, float]]]:
        """
        Generates an SVG string representation of a molecule and computes normalized coordinates for carbon atoms.

        This function draws the given RDKit molecule as an SVG, centers it within the specified dimensions,
        and returns both the SVG string and a dictionary of normalized (x, y) coordinates for each carbon atom.

        Args:
            mol: RDKit molecule object to be drawn.
            molWidth (int, optional): Width of the molecule drawing area in pixels. Defaults to 1000.
            molHeight (int, optional): Height of the molecule drawing area in pixels. Defaults to 600.
            svgWidth (int, optional): Total SVG width in pixels. Defaults to 1200.
            svgHeight (int, optional): Total SVG height in pixels. Defaults to 700.

        Returns:
            tuple: (svg_string, new_xy3) where svg_string is the SVG representation of the molecule,
                   and new_xy3 is a dict mapping atom indices to normalized (x, y) coordinates.
        """

        translateWidth = int((svgWidth - molWidth) / 2)
        translateHeight = int((svgHeight - molHeight) / 2)

        d2d = Draw.rdMolDraw2D.MolDraw2DSVG(molWidth, molHeight)
        d2d.drawOptions().minFontSize = 18

        d2d.DrawMolecule(mol)
        d2d.TagAtoms(mol)
        d2d.FinishDrawing()
        sss = d2d.GetDrawingText().replace(
            f"width='{molWidth}px' height='{molHeight}px'",
            f"width={molWidth} height={molHeight}",
        )

        sss = sss.replace("fill:#FFFFFF", "fill:none").replace(
            "<svg", '<svg class="center"'
        )

        sss = sss.replace(
            f"<!-- END OF HEADER -->",
            f"<!-- END OF HEADER -->\n<g transform='translate({translateWidth}, {translateHeight})'>",
        )
        sss = sss.replace("</svg>", "</g>\n</svg>")
        sss = sss.replace(
            f"width={molWidth} height={molHeight} viewBox='0 0 {molWidth} {molHeight}'",
            f"width='78%' height='100%' viewBox='0 0 {svgWidth} {svgHeight}'",
        )

        idx_list = []
        xxx = []
        yyy = []

        new_xy3 = {}
        for atom in mol.GetAtoms():
            if atom.GetSymbol() == "C":
                idx = atom.GetIdx()
                point = d2d.GetDrawCoords(idx)
                idx_list.append(idx)
                xxx.append(point.x / molWidth)
                yyy.append(point.y / molHeight)
                new_xy3[idx] = (point.x / molWidth, point.y / molHeight)

        return sss, new_xy3

    def create_expected_molecule_from_molfilestring(
        self,
        molfilestr: str,
        carbonAtomsInfo: pd.DataFrame,
        df: pd.DataFrame,
        prediction_from_nmrshiftdb: bool,
        JEOL_predict: bool,
    ) -> expectedmolecule.expectedMolecule:
        """
        Creates an expectedMolecule object from a molfile string and associated carbon atom information.

        This function initializes an expectedMolecule using the provided molfile string,
        carbon atom data, and optional NMR prediction data.

        Args:
            molfilestr (str): The molfile string representing the molecule.
            carbonAtomsInfo (pd.DataFrame): DataFrame containing information about carbon atoms.
            df (pd.DataFrame): DataFrame with C13 prediction data.
            prediction_from_nmrshiftdb (bool): Whether to use NMRShiftDB predictions.

        Returns:
            expectedmolecule.expectedMolecule: The constructed expectedMolecule object.
        """

        mol = expectedmolecule.expectedMolecule(
            molfilestr,
            is_smiles=False,
            carbonAtomsInfo=carbonAtomsInfo,
            mnova_c13predictions=df,
            predict_from_nmrshiftdb=prediction_from_nmrshiftdb,
            JEOL_predict=JEOL_predict,
        )

        return mol

    def init_h1_and_pureshift_from_c13_hsqc_hmbc_cosy(
        self,
    ) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """Build H1 and pureshift DataFrames with HSQC as the primary source.

        HSQC f2_ppm values are always used for chemical shifts and intensity.
        If 1D proton data is already present in self.h1_df (populated earlier in
        the pipeline), J-coupling values are merged in by nearest-ppm matching
        within protonSeparation tolerance.  This preserves J-coupling information
        while ensuring shift assignments are anchored to the 2D HSQC grid.

        Returns:
            tuple: (h1_df, pureshift_df) — both derived from HSQC, h1_df
            supplemented with J-coupling from 1D proton where available.
        """
        # Capture any pre-existing 1D proton data before overwriting.
        # J-coupling values (jCouplingVals, jCouplingClass) will be merged
        # back in after HSQC construction if actual coupling data is present.
        h1_1d_source = self.h1_df.copy() if not self.h1_df.empty else None

        # ── Primary: build H1 from HSQC ──────────────────────────────────────
        self.h1_df = pd.DataFrame(
            columns=[
                g.PPM,
                g.NUMPROTONS,
                g.INTEGRAL,
                g.J_COUPLING_VALS,
                g.J_COUPLING_CLASS,
                g.INTENSITY,
                g.RANGE,
                g.SIGNALTYPE,
            ]
        )
        self.h1_df[g.PPM] = self.hsqc_df[g.F2_PPM].copy()
        self.h1_df[g.SIGNALTYPE] = self.hsqc_df[g.SIGNALTYPE].copy()
        if g.JASON_ID in self.hsqc_df.columns:
            # the proton's signal is its HSQC peak
            self.h1_df[g.JASON_ID] = self.hsqc_df[g.JASON_ID].copy()

        # keep only rows where signaltype is 'Compound' or "" (empty)
        self.h1_df = self.h1_df[
            (self.h1_df[g.SIGNALTYPE] == "Compound") | (self.h1_df[g.SIGNALTYPE] == 0)
        ]

        self.h1_df[g.NUMPROTONS] = -1
        self.h1_df[g.INTEGRAL] = -1
        self.h1_df[g.J_COUPLING_VALS] = ""
        self.h1_df[g.J_COUPLING_CLASS] = ""
        self.h1_df[g.INTENSITY] = self.hsqc_df[g.INTENSITY].copy()
        self.h1_df[g.RANGE] = 0.0

        self.h1_df = self.h1_df.sort_values(g.PPM, ascending=False, ignore_index=True)
        self.h1_df.index = self.h1_df.index + 1

        # ── Supplement: merge J-coupling from 1D proton ──────────────────────
        # Only attempted when the saved source actually contains coupling data
        # (pureshift and HSQC-derived sources have empty jCouplingVals).
        if (
            h1_1d_source is not None
            and g.J_COUPLING_VALS in h1_1d_source.columns
            and not h1_1d_source[g.J_COUPLING_VALS].eq("").all()
        ):
            logger.debug("Supplementing HSQC-derived H1 with J-coupling from 1D proton")
            tol = self.problemdata_json.protonSeparation
            for idx, row in self.h1_df.iterrows():
                nearest = h1_1d_source.iloc[
                    (h1_1d_source[g.PPM] - row[g.PPM]).abs().argsort()[:1]
                ]
                if (
                    not nearest.empty
                    and abs(nearest.iloc[0][g.PPM] - row[g.PPM]) <= tol
                ):
                    self.h1_df.at[idx, g.J_COUPLING_VALS] = nearest.iloc[0][g.J_COUPLING_VALS]
                    self.h1_df.at[idx, g.J_COUPLING_CLASS] = nearest.iloc[0][g.J_COUPLING_CLASS]

        # pureshift is a copy of the HSQC-derived H1 (no J-coupling by design)
        self.pureshift_df = self.h1_df.copy()

        return self.h1_df, self.pureshift_df

    def init_pureshift_from_h1(self) -> pd.DataFrame:
        """
        Initializes the pureshift DataFrame from the H1 DataFrame if not already present.

        This function copies the H1 DataFrame to the pureshift DataFrame if pureshift data is missing,
        and returns the resulting pureshift DataFrame.

        Returns:
            pd.DataFrame: The pureshift DataFrame.
        """

        if "H1_pureshift" in self.available_experiments:
            return self.pureshift_df

        if not self.h1_df.empty:
            self.pureshift_df = self.h1_df.copy()
        return self.pureshift_df

    def init_h1_from_pureshift(self) -> pd.DataFrame:
        """
        Initializes the H1 DataFrame from the pureshift DataFrame if H1 data is missing.

        This function creates the H1 DataFrame using information from the pureshift DataFrame,
        ensuring the correct columns and ordering for downstream NMR analysis. If H1 data is already present,
        it returns the existing H1 DataFrame.

        Returns:
            pd.DataFrame: The H1 DataFrame.
        """

        if "H1_1D" in self.available_experiments:
            return self.h1_df
        if "H1_pureshift" not in self.available_experiments:
            return self.h1_df

        h1_df = pd.DataFrame(
            columns=[
                g.PPM,
                g.NUMPROTONS,
                g.INTEGRAL,
                g.J_COUPLING_VALS,
                g.J_COUPLING_CLASS,
                g.INTENSITY,
                g.RANGE,
                g.SIGNALTYPE,
            ]
        )
        h1_df[g.PPM] = self.pureshift_df[g.PPM].copy()
        h1_df[g.SIGNALTYPE] = self.pureshift_df[g.SIGNALTYPE].copy()

        # keep only rows where signaltype is 'Compound' or  "" (empty)

        h1_df = h1_df[(h1_df[g.SIGNALTYPE] == "Compound") | (h1_df[g.SIGNALTYPE] == 0)]

        h1_df[g.NUMPROTONS] = -1
        h1_df[g.INTEGRAL] = -1
        h1_df[g.J_COUPLING_VALS] = ""
        h1_df[g.J_COUPLING_CLASS] = ""
        h1_df[g.INTENSITY] = 1.0
        h1_df[g.RANGE] = 0.0

        # order h1_df by ppm in place highest to lowest, reset index to 1,2,3,4,5...
        h1_df = h1_df.sort_values(g.PPM, ascending=False, ignore_index=True)
        h1_df.index = h1_df.index + 1

        return h1_df

    def add_CH0_CH1_CH2_CH3_CH3CH1_to_C13_df(self) -> None:
        """
        Labels C13 DataFrame rows with CH0, CH1, CH2, CH3, and CH3CH1 group information using HSQC data.

        This function updates the C13 DataFrame to indicate the type of each carbon atom (e.g., CH0, CH1, CH2, CH3, CH3CH1, quaternary)
        based on matching chemical shifts with the HSQC DataFrame, and sets the number of protons accordingly.
        """

        # label c13 values as CH2 or not using the hsqc_df_
        self.c13_df[g.CH0] = False
        self.c13_df[g.CH1] = False
        self.c13_df[g.CH2] = False
        self.c13_df[g.CH3] = False
        self.c13_df[g.CH3CH1] = False
        self.c13_df[g.QUATERNARY_CARBON] = False
        self.c13_df[g.NUMPROTONS] = -1

        for idx, hsqc_row in self.hsqc.iterrows():
            hsqc_ppm = hsqc_row[g.F1_PPM]
            c13_rows = self.c13_df[self.c13_df[g.PPM] == hsqc_ppm]

            if hsqc_ppm in self.c13_df[g.PPM].values:
                for column in [g.NUMPROTONS, g.CH1, g.CH2, g.CH3, g.CH3CH1]:
                    self.c13_df.loc[c13_rows.index, column] = hsqc_row[column].values[0]

        # label all rows in c13_df as CH0 where numProtons is -1
        self.c13_df.loc[self.c13_df[g.NUMPROTONS] == -1, g.CH0] = True
        self.c13_df.loc[self.c13_df[g.NUMPROTONS] == -1, g.NUMPROTONS] = 0

        self.c13

    def add_CH0_CH1_CH2_CH3_CH3CH1_to_C13(self) -> None:
        """
        Labels C13 DataFrame rows with CH0, CH1, CH2, CH3, and CH3CH1 group information using HSQC data.

        This function updates the C13 DataFrame to indicate the type of each carbon atom (e.g., CH0, CH1, CH2, CH3, CH3CH1, quaternary)
        based on matching chemical shifts with the HSQC DataFrame, and sets the number of protons accordingly.
        """

        # label c13 values as CH2 or not using the hsqc_df_
        self.c13[g.CH0] = False
        self.c13[g.CH1] = False
        self.c13[g.CH2] = False
        self.c13[g.CH3] = False
        self.c13[g.CH3CH1] = False
        self.c13[g.QUATERNARY_CARBON] = False
        self.c13[g.NUMPROTONS] = -1

        for idx, ppm in zip(self.c13.index, self.c13[g.PPM]):
            if ppm in self.hsqc[g.F1_PPM].values:
                self.c13.loc[idx, g.CH2] = self.hsqc_df[self.hsqc[g.F1_PPM] == ppm][g.CH2].values[0]
                self.c13.loc[idx, g.NUMPROTONS] = 2

        # label c13 values as quaternary if not present in hsqc_df
        for idx, ppm in zip(self.c13.index, self.c13[g.PPM]):
            if ppm not in self.hsqc[g.F1_PPM].values:
                self.c13.loc[idx, g.QUATERNARY_CARBON] = True
                self.c13.loc[idx, g.CH0] = True
                self.c13.loc[idx, g.NUMPROTONS] = 0

        # label c13 values as CH3CH if quaternary and CH2 both False
        for idx, ppm in zip(self.c13.index, self.c13[g.PPM]):
            if not self.c13.loc[idx, g.QUATERNARY_CARBON] and not self.c13.loc[idx, g.CH2]:
                self.c13.loc[idx, g.CH3CH1] = True

    def init_CH_CH3_HSQC_from_DDEPT_CH3_only(self) -> None:
        """
        Updates HSQC DataFrames with CH3 and CH1 group assignments using DDEPT CH3-only experiment data.

        This function sets the CH3 and CH1 columns in the HSQC DataFrames based on the presence of CH3 signals
        in the DDEPT CH3-only experiment, ensuring correct group assignments for downstream analysis.

        Matches directly against self.hsqc's own F1 values, using the DDEPT
        peak's original (pre-snap) value and an explicit tolerance check --
        deliberately not by comparing the two tables' post-snap values for
        equality. self.ddept_ch3_only and self.hsqc are snapped against the
        same self.c13 reference list, but independently; if two entries in
        that reference list sit closer together than the natural difference
        between two separate peak-picks of the same real carbon (one from
        HSQC, one from the DDEPT experiment), the two tables can legitimately
        snap to different, both genuinely close, references -- which breaks
        an equality match even though the underlying carbon is the same one.
        Matching directly against HSQC's own values sidesteps that entirely.
        """
        if self.ddept_ch3_only.empty:
            return

        if g.CH1 not in self.hsqc_df.columns:
            self.hsqc_df[g.CH1] = False
        if g.CH3 not in self.hsqc_df.columns:
            self.hsqc_df[g.CH3] = False
        if g.CH1 not in self.hsqc.columns:
            self.hsqc[g.CH1] = False
        if g.CH3 not in self.hsqc.columns:
            self.hsqc[g.CH3] = False

        orig_col = g.F1_PPM + "_orig"
        tolerance = self.problemdata_json.carbonSeparation

        for idx in self.ddept_ch3_only.index:
            # self.ddept_ch3_only now always goes through snap() (exact mode
            # included, at tolerance 0.0), so orig_col should always be
            # present -- this fallback only guards against some other,
            # unanticipated path leaving it unset.
            if orig_col in self.ddept_ch3_only.columns:
                ddept_ppm = self.ddept_ch3_only.loc[idx, orig_col]
            else:
                ddept_ppm = self.ddept_ch3_only.loc[idx, g.F1_PPM]

            # Margin-based ambiguity, matching tidyup_ppm_values -- see its
            # docstring/inline comment for why this isn't an absolute
            # window check. Only relevant once the nearest HSQC carbon
            # would be accepted at all.
            distinct_vals = sorted(
                set(self.hsqc[g.F1_PPM]), key=lambda c: abs(ddept_ppm - c)
            )
            if not distinct_vals:
                continue
            nearest_val = distinct_vals[0]
            nearest_dist = abs(ddept_ppm - nearest_val)
            if not self.within_tolerance(ddept_ppm, nearest_val, tolerance):
                continue
            if len(distinct_vals) >= 2:
                second_val = distinct_vals[1]
                second_dist = abs(ddept_ppm - second_val)
                if (second_dist - nearest_dist) <= tolerance:
                    reason = (
                        "carbon ambiguous: within tolerance of multiple "
                        f"values ({nearest_val:.4f}, {second_val:.4f} ppm)"
                    )
                    if idx in self.ddept_ch3_only_all.index:
                        self.ddept_ch3_only_all.loc[idx, g.USED_IN_SOLUTION] = False
                        self.ddept_ch3_only_all.loc[idx, g.EXCLUSION_REASON] = reason
                    continue

            matches = self.hsqc[g.F1_PPM] == nearest_val
            self.hsqc.loc[matches, g.CH3] = True
            self.hsqc.loc[matches, g.CH1] = False

        # update hsqc_df with CH3 and CH1 values from hsqc
        self.hsqc_df[g.CH3] = self.hsqc[g.CH3]
        self.hsqc_df[g.CH1] = self.hsqc[g.CH1]

    def init_c13_from_hsqc_and_hmbc(self) -> Tuple[pd.DataFrame, bool]:
        """
        Initializes the C13 DataFrame using HSQC and HMBC experiment data.

        This function generates a C13 DataFrame by combining and processing chemical shift values from the HSQC and HMBC DataFrames,
        assigning group labels (CH0, CH1, CH2, CH3, CH3CH1, quaternary) and the number of protons for each carbon resonance.
        If C13 data is already present, it returns the existing DataFrame and False.

        Returns:
            tuple: (c13_df, created) where c13_df is the resulting C13 DataFrame and created is a boolean indicating if new data was created.
        """

        if "C13_1D" in self.available_experiments:
            return self.c13_df, False

        # HMBC peaks typed non-compound in the input (artifact, impurity, solvent -- by Mnova
        # or by the peak refinement) must not become quaternary carbons. Marked, not dropped;
        # the f2 snap and the f1 clustering below only use active rows.
        if g.SIGNALTYPE in self.hmbc_df.columns and len(self.hmbc_df):
            st_ = self.hmbc_df[g.SIGNALTYPE]
            non_compound = ~((st_ == g.COMPOUND) | (st_ == 0) | (st_ == ""))
            if non_compound.any():
                self.hmbc_df = self.mark_excluded_rows(
                    self.hmbc_df, non_compound, "typed non-compound in the input"
                )

        # replace values for f2_ppm in hmbc starting from f2_ppm hsqc
        self.hmbc_df = self.snap(
                self.hmbc_df,
                sorted(self.hsqc[g.F2_PPM].unique().tolist(), reverse=True),
                g.F2_PPM,
                self.problemdata_json.protonSeparation,
                detect_ambiguity=True,
            proton_dim=True,
            spectrum_label="HMBC",
            )

        # ambiguous rows first -- equally close to two+ HSQC protons, so
        # forcing a match would invent a preference the data doesn't
        # support (see tidyup_ppm_values docstring) -- then the plain
        # not-found case. mark_excluded_rows leaves an already-excluded
        # row's reason alone, so the ambiguous ones keep their specific
        # reason rather than being overwritten by the generic one below.
        self.hmbc_df = self.mark_excluded_rows(
            self.hmbc_df,
            self.hmbc_df[g.F2_PPM + "_ambiguous"],
            self._ambiguous_reason(self.hmbc_df, g.F2_PPM, "proton"),
        )

        # mark (do not drop) any hmbc row whose proton is not found within
        # tolerance against HSQC's own proton set -- e.g. a real OH/NH
        # correlation, or simply a proton not yet picked in HSQC. The row
        # stays in self.hmbc_df with its original value; it just doesn't
        # feed anything below.
        self.hmbc_df = self.mark_excluded_rows(
            self.hmbc_df,
            self.hmbc_df[g.F2_PPM + "_prob"] == 0,
            "no proton within tolerance against HSQC",
        )

        # find all f1_ppm HMBC idx resonances that are not showing up in the HSQC f2_ppm
        # (only rows still active -- an f2-excluded row shouldn't also feed
        # the quaternary-candidate clustering below)
        iii = []
        for i in self.active_rows(self.hmbc_df).index:
            f1_val = self.hmbc_df.loc[i, g.F1_PPM]
            found_in_hsqc = any(
                self.within_tolerance(f1_val, c, self.problemdata_json.carbonSeparation)
                for c in self.hsqc[g.F1_PPM].unique()
            )
            if not found_in_hsqc:
                iii.append(i)

        # keep only the unique hmbc resonances not in f1_ppm HSQC
        # get a list of the hmbc resonances
        hmbcs = self.hmbc_df.loc[iii, g.F1_PPM].tolist()
        unique_hmbc = []

        # start with first hmbc value in the hmbc list, then group every
        # other value in the list that's within tolerance of it; repeat on
        # what's left until the list is empty
        while len(hmbcs):
            # choose first from the list
            p0 = hmbcs[0]
            # find list of hmbc values that are similar to the first in the list
            similar_hmbcs = [
                p
                for p in hmbcs
                if self.within_tolerance(p, p0, self.problemdata_json.carbonSeparation)
            ]
            # save the list
            unique_hmbc.append(similar_hmbcs)

            # keep only hmbc values that were not similar
            hmbcs = [
                p
                for p in hmbcs
                if not self.within_tolerance(p, p0, self.problemdata_json.carbonSeparation)
            ]

        # create an array of mean values for hmbc f1_ppm not found in hsqc f1_ppm
        mean_unique_hmbc_vals = [np.mean(h) for h in unique_hmbc]

        # rows already excluded (f2 check above) are set aside here, untouched,
        # and reattached after the snap below -- they must not be re-snapped
        # (that would silently overwrite the very value we're keeping for
        # reporting) and must not contribute to the f1 clustering above
        excluded_hmbc_rows = self.hmbc_df[~self.hmbc_df[g.USED_IN_SOLUTION]]

        # tidyup f1_ppm values in hmbc that are not in f1_ppm HSQC. No
        # separate exact_ppm_values branch needed here -- self.snap()
        # already handles that internally (tolerance 0.0 in exact mode,
        # i.e. must be genuinely, exactly present in the reference list).
        hmbc_1 = self.snap(
            self.hmbc_df.loc[iii],
            mean_unique_hmbc_vals,
            g.F1_PPM,
            self.problemdata_json.carbonSeparation,
        )

        # tidyup f1_ppm values in hmbc that are in f1_ppm HSQC
        hmbc_2 = self.snap(
            self.active_rows(self.hmbc_df).drop(iii),
            self.hsqc[g.F1_PPM].unique(),
            g.F1_PPM,
            self.problemdata_json.carbonSeparation,
        )

        # rejoin the two active parts of HMBC data, plus the untouched
        # excluded rows set aside above (kept, not dropped)
        self.hmbc_df = pd.concat([hmbc_1, hmbc_2, excluded_hmbc_rows])
        self.hmbc_df.sort_index(inplace=True)

        # add f2p_ppm column to HSQC and HMBC tables
        # f2p_ppm is C13 one to one relation between f1_ppm and f2_ppm in HSQC
        self.hmbc_df[g.F2P_PPM] = 0.0
        for idx, f2ppmHSQC, f1ppmHSQC in zip(
            self.hsqc.index, self.hsqc[g.F2_PPM], self.hsqc[g.F1_PPM]
        ):
            self.hmbc_df.loc[self.hmbc_df[g.F2_PPM] == f2ppmHSQC, g.F2P_PPM] = f1ppmHSQC

        # return list of C13 values (excluded hmbc rows, kept above for
        # reporting, must not contribute a carbon here)
        c13_list = sorted(
                set(self.active_rows(self.hmbc_df)[g.F1_PPM]).union(
                set(self.active_rows(self.hmbc_df)[g.F2P_PPM]), set(self.hsqc[g.F1_PPM])
            ),
            reverse=True,
        )

        # create a dataframe of C13 values
        self.c13_df = pd.DataFrame(c13_list, columns=[g.PPM])
        self.c13_df[g.SIGNALTYPE] = g.COMPOUND
        self.c13_df.index = self.c13_df.index + 1

        # label c13 values as CH2 or not using the hsqc
        self.c13_df[g.CH2] = False
        if g.NUMPROTONS not in self.c13_df.columns:
            self.c13_df[g.NUMPROTONS] = -1

        CH2_hsqc_df = self.hsqc[self.hsqc[g.CH2]]
        for idx, ppm in zip(self.c13_df.index, self.c13_df[g.PPM]):
            if ppm in CH2_hsqc_df[g.F1_PPM].values:
                self.c13_df.loc[idx, g.CH2] = True

        #  label c13 values as quaternary if not present in hsqc
        self.c13_df[g.QUATERNARY_CARBON] = False
        self.c13_df[g.CH0] = False
        for idx, ppm in zip(self.c13_df.index, self.c13_df[g.PPM]):
            if ppm not in self.hsqc[g.F1_PPM].values:
                self.c13_df.loc[idx, g.QUATERNARY_CARBON] = True
                self.c13_df.loc[idx, g.CH0] = True

        # label c13 values as CH3CH if quaternary and CH2 both False
        self.c13_df[g.CH3CH1] = False
        CH3CH1_hsqc_df = self.hsqc[self.hsqc[g.CH3CH1]]
        for idx, ppm in zip(self.c13_df.index, self.c13_df[g.PPM]):
            if ppm in CH3CH1_hsqc_df[g.F1_PPM].values:
                self.c13_df.loc[idx, g.CH3CH1] = True

        # label c13 values as CH3 if any CH3 values in hsqc
        self.c13_df[g.CH3] = False
        self.c13_df[g.CH1] = False
        if g.NUMPROTONS not in self.c13_df.columns:
            self.c13_df[g.NUMPROTONS] = -1
        CH3_hsqc_df = self.hsqc[self.hsqc[g.CH3]]
        if not CH3_hsqc_df.empty:
            for idx, ppm in zip(self.c13_df.index, self.c13_df[g.PPM]):
                if ppm in CH3_hsqc_df[g.F1_PPM].values:
                    self.c13_df.loc[idx, g.CH3] = True

        # label c13 values as CH1 if any CH1 values in hsqc
        CH1_hsqc_df = self.hsqc[self.hsqc[g.CH1]]
        if not CH1_hsqc_df.empty:
            for idx, ppm in zip(self.c13_df.index, self.c13_df[g.PPM]):
                if ppm in CH1_hsqc_df[g.F1_PPM].values:
                    self.c13_df.loc[idx, g.CH1] = True

        self.c13_df.loc[self.c13_df[g.CH3], g.NUMPROTONS] = 3
        self.c13_df.loc[self.c13_df[g.CH2], g.NUMPROTONS] = 2
        self.c13_df.loc[self.c13_df[g.CH1], g.NUMPROTONS] = 1
        self.c13_df.loc[self.c13_df[g.CH0], g.NUMPROTONS] = 0

        return self.c13_df, True

    def check_what_experiments_are_present(self) -> None:
        """Build the set of available experiments from submitted data."""
        self.available_experiments = frozenset(self.expts_available)

    # def check_what_experiments_are_present(self) -> None:
    #     """Build the set of available experiments from submitted data."""
    #     self.c13_df.loc[self.c13_df[g.QUATERNARY_CARBON], g.NUMPROTONS] = 0

    def check_h1_pureshift_not_empty(self) -> Tuple[bool, str]:
        """
        Checks if the H1 or pureshift DataFrames are not empty and initializes the H1 DataFrame accordingly.

        This function verifies the presence of H1 or pureshift data, attempts to extract valid H1 signals,
        and returns a tuple indicating success and a status message.

        Returns:
            tuple: (success, message) where success is a boolean indicating if H1 data is present,
                   and message is a string describing the result.
        """
        if not self.pureshift_df.empty:
            self.h1 = self.pureshift_df[
                (self.pureshift_df[g.SIGNALTYPE] == g.COMPOUND)
                | (self.pureshift_df[g.SIGNALTYPE] == 0)
            ][_keep_jason_id(self.pureshift_df, [g.PPM])].copy()
            if self.h1.empty:
                # maybe user forgot to set type to compound so search for "" in Type column
                self.h1 = self.pureshift_df[self.pureshift_df[g.SIGNALTYPE] == ""][
                    _keep_jason_id(self.pureshift_df, [g.PPM])
                ].copy()
                self.h1[g.SIGNALTYPE] = g.COMPOUND
            if self.h1.empty:
                warning_dialog(
                    "H1 Excel Sheet is Empty", "Error in Excel Sheet", self.qtstarted
                )
                return False, "h1 is empty"
        elif not self.h1_df.empty:
            self.h1 = self.h1_df[_keep_jason_id(self.h1_df, [g.PPM])].copy()
        else:
            warning_dialog(
                "H1_df or pureshift_df excel sheet is empty",
                "Error in Excel Sheet",
                self.qtstarted,
            )
            return False, "No pureshift_df or h1_df"

        return True, "h1 is not empty"

    def check_c13_not_empty(self) -> Tuple[bool, str]:
        """
        Checks if the C13 DataFrame is not empty and initializes the C13 DataFrame accordingly.

        This function verifies the presence of C13 data, attempts to extract valid C13 signals,
        and returns a tuple indicating success and a status message.

        Returns:
            tuple: (success, message) where success is a boolean indicating if C13 data is present,
                   and message is a string describing the result.
        """
        if self.c13_df.empty:
            warning_dialog(
                "C13 Excel Sheet is Empty", "Error in Excel File", self.qtstarted
            )
            return False, "c13 is empty"
        else:
            self.c13 = self.c13_df[
                (self.c13_df[g.SIGNALTYPE] == g.COMPOUND) | (self.c13_df[g.SIGNALTYPE] == 0)
            ][_keep_jason_id(self.c13_df, [g.PPM])].copy()
            if self.c13.empty:
                # maybe user forgot to set type to compound so search for "" in Type column
                self.c13 = self.c13_df[self.c13_df[g.SIGNALTYPE] == ""][
                    _keep_jason_id(self.c13_df, [g.PPM])
                ].copy()
                self.c13[g.SIGNALTYPE] = g.COMPOUND
            if self.c13.empty:
                warning_dialog(
                    "C13 Excel Sheet is Empty", "Error in Excel File", self.qtstarted
                )
                return False, "c13 is empty"

        if g.NUMPROTONS not in self.c13.columns:
            self.c13[g.NUMPROTONS] = -1
        if g.ATTACHED_PROTONS not in self.c13.columns:
            self.c13[g.ATTACHED_PROTONS] = -1
        if g.CH0 not in self.c13.columns:
            self.c13[g.CH0] = False
        if g.CH1 not in self.c13.columns:
            self.c13[g.CH1] = False
        if g.CH2 not in self.c13.columns:
            self.c13[g.CH2] = False
        if g.CH3 not in self.c13.columns:
            self.c13[g.CH3] = False
        if g.CH3CH1 not in self.c13.columns:
            self.c13[g.CH3CH1] = False
        if g.QUATERNARY_CARBON not in self.c13.columns:
            self.c13[g.QUATERNARY_CARBON] = False

        for CHn in [g.CH0, g.CH1, g.CH2, g.CH3, g.CH3CH1, g.QUATERNARY_CARBON, g.NUMPROTONS]:
            if CHn in self.c13_df.columns:
                self.c13[CHn] = self.c13_df[
                    (self.c13_df[g.SIGNALTYPE] == g.COMPOUND)
                    | (self.c13_df[g.SIGNALTYPE] == 0)
                ][CHn].copy()

        # add two to numProtons for CH2
        self.c13.loc[self.c13[g.CH2], g.NUMPROTONS] = 2
        # add one to numProtons for CH3CH1
        self.c13.loc[self.c13[g.CH3CH1], g.NUMPROTONS] = 1
        # add zero to numProtons for quaternary
        self.c13.loc[self.c13[g.QUATERNARY_CARBON], g.NUMPROTONS] = 0
        self.c13.loc[self.c13[g.CH0], g.NUMPROTONS] = 0
        # add three to numProtons for CH3
        self.c13.loc[self.c13[g.CH3], g.NUMPROTONS] = 3

        self.c13.loc[:, g.ATTACHED_PROTONS] = self.c13[g.NUMPROTONS]

        return True, "c13 is not empty"

    def check_hsqc_df_not_empty(self) -> Tuple[bool, str]:
        """
        Checks if the HSQC DataFrame is not empty and initializes the HSQC DataFrame accordingly.

        This function verifies the presence of HSQC data, attempts to extract valid HSQC signals,
        and returns a tuple indicating success and a status message.

        Returns:
            tuple: (success, message) where success is a boolean indicating if HSQC data is present,
                   and message is a string describing the result.
        """

        if not self.hsqc_df.empty:
            # copy rows where signaltype is Compound or 0
            self.hsqc = self.hsqc_df[
                (self.hsqc_df[g.SIGNALTYPE] == g.COMPOUND) | (self.hsqc_df[g.SIGNALTYPE] == 0)
            ][
                _keep_jason_id(
                    self.hsqc_df,
                    [g.F2_PPM, g.F1_PPM, g.INTENSITY, g.SIGNALTYPE, "Annotation"],
                )
            ].copy()

        if self.hsqc.empty:
            # maybe user forgot to set type to compound so search for "" in Type column
            self.hsqc = self.hsqc_df[self.hsqc_df[g.SIGNALTYPE] == ""][
                _keep_jason_id(
                    self.hsqc_df,
                    [g.F2_PPM, g.F1_PPM, g.INTENSITY, g.SIGNALTYPE, "Annotation"],
                )
            ].copy()
            self.hsqc[g.SIGNALTYPE] = g.COMPOUND

        if self.hsqc.empty:
            warning_dialog(
                "HSQC excel Sheet is Empty", "Error in Excel File", self.qtstarted
            )
            return False, "hsqc is empty"
        else:
            self.hsqc["f1_i"] = -1
            self.hsqc["f2_i"] = -1
            self.hsqc["f2p_i"] = -1
            self.hsqc["f1C_i"] = "-1"
            self.hsqc["f2H_i"] = "-1"
            self.hsqc["f2Cp_i"] = "-1"
            self.hsqc["f2p_ppm"] = -1.0

            self.hsqc[g.CH2] = False
            self.numtimes_HSQC_CH2_set_to_FALSE += 1
            self.hsqc[g.CH3CH1] = False
            self.hsqc[g.CH3] = False
            self.hsqc[g.CH1] = False
            self.hsqc[g.CH0] = False
            self.hsqc[g.QUATERNARY_CARBON] = False

            self.hsqc[g.NUMPROTONS] = -1
            self.hsqc[g.ATTACHED_PROTONS] = -1
            self.hsqc[g.F2_INTEGRAL] = -1
            return True, "hsqc is not empty"

    def within_tolerance(self, value: float, reference: float, tolerance: float) -> bool:
        """
        Explicit, hard ppm-distance check: True iff value is within
        tolerance of reference -- scaled by g.EFFECTIVE_TOLERANCE_MULTIPLIER
        so this reproduces the old pdf()==0 gate's actual results for
        already-declared tolerance values (see that constant's docstring
        for why). This replaces every use of
        ``scipy.stats.norm.pdf(...) == 0`` / ``> 0`` as a proximity gate
        throughout this file: pdf() only reaches literal float 0.0 at
        roughly 39 standard deviations from the mean, not at the declared
        tolerance itself, so a gate built directly on it was really testing
        against that much wider effective boundary all along. This method
        makes that boundary an explicit, intentional number instead of an
        accident of floating-point underflow, while keeping today's results
        the same as before.
        """
        return abs(value - reference) <= tolerance * g.EFFECTIVE_TOLERANCE_MULTIPLIER

    def tidyup_ppm_values(
        self,
        df: pd.DataFrame,
        true_values: list,
        column_name: str,
        ppm_tolerance: float = 0.005,
        detect_ambiguity: bool = False,
        ambiguity_margin: float = None,
    ) -> pd.DataFrame:
        """
        Adjusts chemical shift values in a DataFrame to their nearest true values within a specified tolerance.

        This function creates new columns for the original values and whether
        the adjusted value is genuinely within tolerance of the original,
        then replaces each value in the specified column with its nearest
        value from a provided list.

        Args:
            df (pd.DataFrame): The DataFrame containing chemical shift values to adjust.
            true_values (list): List of reference values to match against.
            column_name (str): Name of the column in df to adjust.
            ppm_tolerance (float, optional): Hard ppm distance a match must fall within. Defaults to 0.005.
            detect_ambiguity (bool, optional): When True, also check
                whether the row's original value sits close to half-way
                between its nearest and second-nearest distinct reference
                value -- not merely whether more than one reference value
                happens to fall within some fixed window (tried and
                rejected; see the inline comment where this is computed
                for why). Only evaluated once the nearest candidate would
                otherwise be accepted. When ambiguous,
                ``{column}_ambiguous`` is True and
                ``{column}_ambiguous_candidates`` holds the two contending
                reference values (nearest, second-nearest). Defaults to
                False -- deliberately not used for HSQC's own snap against
                predicted/derived carbon and proton lists, where two
                close-but-genuinely-different peaks are expected and
                normal, not a jitter problem; the caller decides per call
                site.

        Returns:
            pd.DataFrame: The DataFrame with adjusted values and a ``{column}_prob`` column
                (1.0 = within tolerance, 0.0 = not -- kept as a float column, and the name
                kept as "_prob", only for compatibility with every existing ``== 0`` /
                ``!= 0`` check elsewhere in this file; it is no longer a probability).
                When detect_ambiguity is True, also ``{column}_ambiguous`` (bool) and
                ``{column}_ambiguous_candidates`` (list, populated only when ambiguous).
        """

        # The ambiguity margin defaults to the tolerance (the original behaviour).
        # Exact mode passes ppm_tolerance=0.0 but keeps a real margin: two
        # references closer than the margin cannot be told apart by the
        # spectrum, so a pick sitting exactly on one of them is still ambiguous
        # -- whoever placed it (Mnova snap or the refinement) had to choose.
        if ambiguity_margin is None:
            ambiguity_margin = ppm_tolerance

        # make a copy of the column_name adding a suffix orig
        df[f"{column_name}_orig"] = df[column_name]

        # make a "prob" column: 1.0 if the snap below lands within
        # tolerance, 0.0 if not. Column name kept as "_prob" only for
        # compatibility with every existing consumer -- see docstring.
        df[f"{column_name}_prob"] = 0.0

        if detect_ambiguity:
            df[f"{column_name}_ambiguous"] = False
            df[f"{column_name}_ambiguous_candidates"] = [
                [] for _ in range(len(df))
            ]

        # create dataframe with ppm values and their nearest true value
        df[column_name] = df[column_name].apply(
            lambda x: self.find_nearest(true_values, x)
        )

        # explicit tolerance check: was the nearest value actually close
        # enough, or just the least-bad of a bad set? find_nearest above
        # always returns *something*, however far away, so this is the
        # only thing standing between a genuine match and a forced one.
        for idx in df.index:
            orig = df.loc[idx, f"{column_name}_orig"]

            if detect_ambiguity:
                # Margin-based, not absolute-window-based: ambiguity is a
                # relative question -- "does this pick sit close to
                # half-way between its best and next-best candidate" --
                # not "are two candidates within some fixed distance of
                # it". An absolute window (tried first, tight or wide)
                # gets this wrong both ways: too tight, and a pick roughly
                # equidistant between two real peaks that happen to be
                # further apart than the window is missed entirely (it
                # silently gets accepted onto the marginally-nearer one);
                # too wide (e.g. reusing the backward-compatible
                # EFFECTIVE_TOLERANCE_MULTIPLIER window), and ordinary,
                # correctly-picked peaks in any normally-dense spectrum
                # get flagged ambiguous just for having a real neighbour
                # somewhere in that generous radius.
                #
                # Only relevant once the pick would be accepted at all
                # (nearest candidate within tolerance) -- a pick nowhere
                # near anything stays a plain not-found, not ambiguous.
                distinct_vals = sorted(set(true_values), key=lambda t: abs(orig - t))
                if distinct_vals:
                    nearest_val = distinct_vals[0]
                    nearest_dist = abs(orig - nearest_val)
                    if self.within_tolerance(orig, nearest_val, ppm_tolerance) and len(distinct_vals) >= 2:
                        second_val = distinct_vals[1]
                        second_dist = abs(orig - second_val)
                        if (second_dist - nearest_dist) <= ambiguity_margin:
                            df.at[idx, f"{column_name}_ambiguous"] = True
                            df.at[idx, f"{column_name}_ambiguous_candidates"] = [
                                nearest_val, second_val
                            ]
                            # ambiguous is excluded either way -- prob stays 0.0
                            continue

            df.loc[idx, f"{column_name}_prob"] = 1.0 if self.within_tolerance(
                df.loc[idx, column_name],
                orig,
                ppm_tolerance,
            ) else 0.0

        return df

    def _ambiguous_reason(
        self, df: pd.DataFrame, column_name: str, dimension_label: str
    ) -> pd.Series:
        """
        Build a per-row exclusion reason string for ambiguous matches,
        naming the specific candidate values a row was equally close to --
        e.g. "carbon ambiguous: within tolerance of multiple values
        (130.7200, 130.8100 ppm)". dimension_label matches the wording
        already used for the plain not-found case ("carbon"/"proton"), so
        the two reasons read consistently in the Solution Statistics popup.
        """

        def fmt(candidates):
            vals = ", ".join(f"{c:.4f}" for c in sorted(candidates))
            return (
                f"{dimension_label} ambiguous: within tolerance of "
                f"multiple values ({vals} ppm)"
            )

        return df[f"{column_name}_ambiguous_candidates"].apply(fmt)

    def mark_excluded_rows(
        self, df: pd.DataFrame, mask: pd.Series, reason
    ) -> pd.DataFrame:
        """
        Annotate rows of df matching mask as excluded from the solution graph,
        without dropping them from df.

        This replaces the old pattern of ``df.drop(df[df[col + "_prob"] == 0].index)``.
        The row, and its original picked value (already preserved separately by
        tidyup_ppm_values in the ``{column}_orig`` column), stay in df; only the
        two columns below are added or updated, so the row can still be reported
        to the user with the reason it wasn't used, and it never has to be
        guessed-at or recovered later because it was never actually deleted.

        If a row is already excluded (from an earlier check on the same table,
        e.g. F1 already failed before F2 is checked), its existing reason is
        left in place rather than being overwritten by this call.

        Args:
            df: The DataFrame to annotate.
            mask: Boolean Series, same index as df, True for rows to exclude.
            reason: Human-readable reason, used only for rows newly excluded
                by this call. Either a single string applied to every newly
                excluded row, or a pd.Series (same index as df) giving a
                per-row reason -- e.g. an ambiguous-match reason naming the
                specific candidate values for that row.

        Returns:
            The same df (mutated in place and returned, matching the style of
            snap()/tidyup_ppm_values() elsewhere in this file).
        """
        if g.USED_IN_SOLUTION not in df.columns:
            df[g.USED_IN_SOLUTION] = True
        if g.EXCLUSION_REASON not in df.columns:
            df[g.EXCLUSION_REASON] = ""

        newly_excluded = mask & df[g.USED_IN_SOLUTION]
        df.loc[newly_excluded, g.USED_IN_SOLUTION] = False
        if isinstance(reason, pd.Series):
            df.loc[newly_excluded, g.EXCLUSION_REASON] = reason.loc[newly_excluded]
        else:
            df.loc[newly_excluded, g.EXCLUSION_REASON] = reason
        return df

    def active_rows(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Return only the rows of df that are still used in the solution graph
        (i.e. not excluded by mark_excluded_rows). If df has never been through
        mark_excluded_rows, every row is returned unchanged.
        """
        if g.USED_IN_SOLUTION not in df.columns:
            return df
        return df[df[g.USED_IN_SOLUTION]]

    def _report_ppm(self, row: pd.Series, col_orig: str, col: str):
        """
        Per-row fallback for reporting: prefer the original (pre-snap)
        value when that specific row actually has one, else fall back to
        the plain value. A column existing overall doesn't mean every row
        in it is populated -- e.g. a row set aside before Stage B's own
        snap even ran (see build_exclusion_summary's HMBC note) has no
        _orig value despite the column existing for other rows.
        """
        val = row.get(col_orig) if col_orig in row.index else None
        if val is None or (isinstance(val, float) and pd.isna(val)):
            val = row.get(col)
        return round(float(val), 4) if val is not None and pd.notna(val) else None

    def build_exclusion_summary(self) -> dict:
        """
        Build a plain, JSON-serializable summary of which HMBC/COSY/
        HSQC-CLIPCOSY/DDEPT-CH3-only correlations were used vs excluded in
        this solution, for the Solution Statistics popup ("20 out of 25
        HMBC correlations were used", etc.) and its per-experiment "not
        used" tables.

        One entry per experiment type, each with:
            total (int), used (int),
            excluded (list of {f1_ppm, f2_ppm, reason}).

        f1_ppm/f2_ppm come from the row's original (pre-snap) value when
        available, since find_nearest() always overwrites the displayed
        value regardless of match quality -- the original is the value
        that's actually findable in the raw 2D data.

        HMBC is special-cased: it goes through two separate exclusion
        stages -- the earliest F2-vs-HSQC check in init_c13_from_hsqc_and_hmbc
        (Stage A, tracked on self.hmbc_df), and its own F1/F2 checks in
        init_class_from_json (Stage B, tracked on self.hmbc_all). Stage B's
        working table is built from only the rows that survived Stage A
        (self.active_rows(self.hmbc_df)), so anything Stage A already
        excluded never reaches Stage B at all -- self.hmbc_all alone would
        silently omit it. Combining both tables' worth of rows gives the
        true total.
        """
        summary = {}
        for label, df, extra_df in (
            ("hmbc", getattr(self, "hmbc_all", None), getattr(self, "hmbc_df", None)),
            ("cosy", getattr(self, "cosy_all", None), None),
            ("hsqc_clipcosy", getattr(self, "hsqc_clipcosy_all", None), None),
            ("ddept_ch3_only", getattr(self, "ddept_ch3_only_all", None), None),
        ):
            if df is None or df.empty or g.USED_IN_SOLUTION not in df.columns:
                summary[label] = {"total": 0, "used": 0, "excluded": []}
                continue

            f1_col = f"{g.F1_PPM}_orig" if f"{g.F1_PPM}_orig" in df.columns else g.F1_PPM
            f2_col = f"{g.F2_PPM}_orig" if f"{g.F2_PPM}_orig" in df.columns else g.F2_PPM

            total = int(len(df))
            used = int(df[g.USED_IN_SOLUTION].sum())
            excluded_rows = df[~df[g.USED_IN_SOLUTION]]

            excluded = []
            for _, row in excluded_rows.iterrows():
                excluded.append(
                    {
                        "f1_ppm": self._report_ppm(row, f1_col, g.F1_PPM),
                        "f2_ppm": self._report_ppm(row, f2_col, g.F2_PPM),
                        "reason": row.get(g.EXCLUSION_REASON, "") or "",
                    }
                )

            # rows an earlier stage already excluded before this table's
            # own working set was even built (see HMBC docstring note above)
            if extra_df is not None and not extra_df.empty and g.USED_IN_SOLUTION in extra_df.columns:
                extra_f1_col = f"{g.F1_PPM}_orig" if f"{g.F1_PPM}_orig" in extra_df.columns else g.F1_PPM
                extra_f2_col = f"{g.F2_PPM}_orig" if f"{g.F2_PPM}_orig" in extra_df.columns else g.F2_PPM
                extra_excluded_rows = extra_df[~extra_df[g.USED_IN_SOLUTION]]
                total += int(len(extra_excluded_rows))
                for _, row in extra_excluded_rows.iterrows():
                    excluded.append(
                        {
                            "f1_ppm": self._report_ppm(row, extra_f1_col, g.F1_PPM),
                            "f2_ppm": self._report_ppm(row, extra_f2_col, g.F2_PPM),
                            "reason": row.get(g.EXCLUSION_REASON, "") or "",
                        }
                    )

            summary[label] = {"total": total, "used": used, "excluded": excluded}

        return summary

    def add_CH2_CH3CH_to_hsqc_dataframes(self) -> None:
        """
        Updates the HSQC DataFrames with the number of protons and related columns for CH3, CH2, and CH1 groups.

        This function sets the 'numProtons', 'integral', and 'attached_protons' columns in both the main and
        DataFrame versions of HSQC for each group type, ensuring correct assignment for downstream NMR analysis.
        """

        self.hsqc[g.NUMPROTONS] = -1
        self.hsqc[g.INTEGRAL] = -1
        self.hsqc[g.ATTACHED_PROTONS] = -1

        self.hsqc_df[g.NUMPROTONS] = -1
        self.hsqc_df[g.INTEGRAL] = -1
        self.hsqc_df[g.ATTACHED_PROTONS] = -1

        for CHn, nHs in zip([g.CH3, g.CH2, g.CH1], [3, 2, 1]):

            for col_id in [g.NUMPROTONS, g.INTEGRAL, g.ATTACHED_PROTONS]:
                self.hsqc.loc[self.hsqc[CHn], col_id] = nHs
                self.hsqc_df.loc[self.hsqc_df[CHn], col_id] = nHs

    def transfer_hsqc_info_to_h1(self) -> None:
        """
        Transfers group and proton information from the HSQC DataFrame to the H1 DataFrame.

        This function synchronizes CH3CH1, CH3, CH2, CH1, and numProtons columns from HSQC to H1,
        updates attached protons and integrals, and handles special cases for diastereotopic protons.
        """
        # transfer information from the HSQC to the H1
        # check if CH3CH1, CH3, CH2, and CH1 columns are in H1 if not add and set to False

        h1 = self.h1
        hsqc = self.hsqc

        for col in [g.CH3CH1, g.CH3, g.CH2, g.CH1]:
            if col not in h1.columns:
                h1[col] = False

        # copy information from HSQC to H1
        for index, row in hsqc.iterrows():
            h1.loc[h1[g.PPM] == row["f2_ppm"], g.CH3CH1] = row[g.CH3CH1]
            h1.loc[h1[g.PPM] == row["f2_ppm"], g.CH3] = row[g.CH3]
            h1.loc[h1[g.PPM] == row["f2_ppm"], g.CH2] = row[g.CH2]
            h1.loc[h1[g.PPM] == row["f2_ppm"], g.CH1] = row[g.CH1]

        # transfer numProtons from hsqc to h1 if numProtons in h1 == -1
        if h1[h1.numProtons == -1].shape[0] > 0:
            for idx, row in h1[h1.numProtons == -1].iterrows():
                h1.loc[idx, g.NUMPROTONS] = hsqc[hsqc.f2_ppm == row[g.PPM]][
                    g.NUMPROTONS
                ].values[0]

        h1[g.ATTACHED_PROTONS] = h1[g.NUMPROTONS]

        # check if h1 integrals all negative then set to intensity
        if h1[h1[g.INTEGRAL] < 0].shape[0] > 0:
            h1[g.INTEGRAL] = h1[g.NUMPROTONS]

        # set any integral that equals 2 to -2 in h1
        h1.loc[h1[g.INTEGRAL] == 2, g.INTEGRAL] = -2

        # if we have diasteremeric protons then set integral to -1
        # this can be tested if we count the frequency of the values in column f1p_i in h1 and if an equal 2 set the integraal to -1
        unique_f1p_i = h1.f1p_i.unique()
        for f1p_i in unique_f1p_i:
            if h1[h1.f1p_i == f1p_i].shape[0] == 2:
                h1.loc[h1.f1p_i == f1p_i, g.INTEGRAL] = -1

    def transfer_hsqc_info_to_c13(self) -> None:
        """
        Transfers group and proton information from the HSQC DataFrame to the C13 DataFrame.

        This function synchronizes numProtons, CH3, CH2, CH1, and CH3CH1 columns from HSQC to C13,
        and updates CH0 and quaternary flags for carbons with zero protons.

        Returns:
            None
        """
        # transfer information from hsqc to c13

        c13: pd.DataFrame = self.c13
        hsqc: pd.DataFrame = self.hsqc

        if "evidence_based" not in c13.columns:
            c13["evidence_based"] = False

        for idx, row in hsqc.iterrows():
            # search c13 by ppm
            c13.loc[c13[g.PPM] == row.f1_ppm, g.NUMPROTONS] = row[g.NUMPROTONS]
            c13.loc[c13[g.PPM] == row.f1_ppm, g.CH3] = row[g.CH3]
            c13.loc[c13[g.PPM] == row.f1_ppm, g.CH2] = row[g.CH2]
            c13.loc[c13[g.PPM] == row.f1_ppm, g.CH1] = row[g.CH1]
            c13.loc[c13[g.PPM] == row.f1_ppm, g.CH3CH1] = row[g.CH3CH1]
            # Carries forward which rows were resolved by genuine evidence
            # (mnova Annotations / DoubleDept) rather than a shift-heuristic
            # fallback -- see assign_CH3_CH2_CH1_overall and
            # attempt_assignment_CH3_CH2_CH1_to_C13_table.
            c13.loc[c13[g.PPM] == row.f1_ppm, "evidence_based"] = row.get(
                "evidence_based", False
            )

        # any leftover numprotons in c13 == -1 set to 0
        c13.loc[c13[g.NUMPROTONS] == -1, g.NUMPROTONS] = 0
        c13.loc[c13[g.NUMPROTONS] == 0, g.CH0] = True
        c13.loc[c13[g.NUMPROTONS] == 0, g.QUATERNARY_CARBON] = True

        c13[g.ATTACHED_PROTONS] = c13[g.NUMPROTONS]

    def assign_CH3_CH1_in_HSQC_using_expected_molecule(self) -> None:
        """
        Assigns CH3 and CH1 group information in the HSQC DataFrame using the expected molecule's properties.

        This function matches and labels CH3 and CH1 groups in the HSQC data based on the expected
        molecule's group counts and chemical shifts, handling various scenarios for group assignment
        and updating related columns accordingly.
        """
        expected_molecule = self.expected_molecule
        hsqc = self.hsqc

        CH3_mol_df = expected_molecule.molprops_df[expected_molecule.molprops_df.CH3]

        CH3CH1_mol_df = expected_molecule.molprops_df[
            expected_molecule.molprops_df[g.CH3CH1]
        ]

        CH1_mol_df = expected_molecule.molprops_df[expected_molecule.molprops_df.CH1]

        CH3CH1_sym_mol_df = expected_molecule.sym_molprops_df[
            expected_molecule.sym_molprops_df[g.CH3CH1]
        ]
        CH3_sym_mol_df = expected_molecule.sym_molprops_df[
            expected_molecule.sym_molprops_df[g.CH3]
        ]
        CH1_sym_mol_df = expected_molecule.sym_molprops_df[
            expected_molecule.sym_molprops_df[g.CH1]
        ]
        CH1_sym_mol_gt_67_df = CH1_sym_mol_df[CH1_sym_mol_df[g.PPM] >= g.CH1_CH3_PPM_BOUNDARY]
        CH1_sym_mol_lt_67_df = CH1_sym_mol_df[CH1_sym_mol_df[g.PPM] < g.CH1_CH3_PPM_BOUNDARY]

        # Defensive gate: only rows that are BOTH flagged ambiguous AND still
        # genuinely unresolved (numProtons == -1) are eligible for this
        # heuristic reassignment. This mirrors assign_CH3_CH1_in_HSQC_using_H1,
        # which already only ever overwrites numProtons == -1 rows, and
        # protects against ever reassigning a peak the user (or an earlier,
        # higher-confidence step) has already resolved -- even if the CH3CH1
        # flag itself were ever set incorrectly upstream.
        CH3CH1_hsqc_df = hsqc[
            hsqc[g.CH3CH1] & (hsqc[g.NUMPROTONS] == -1)
        ].copy()

        num_CH3CH1_hsqc = CH3CH1_hsqc_df.shape[0]

        if num_CH3CH1_hsqc == 0:
            #  skip if no CH3CH1 groups in HSQC
            return

        if self.dept135_not_used_to_solve_problem:
            if num_CH3CH1_hsqc > CH3CH1_mol_df.shape[0]:
                #  if more CH3CH1 groups in HSQC than expected molecule then we have a problem
                self.fail("CH3CH1 count in HSQC exceeds that of the expected molecule")
                return

        #  check if CH3 groups already assigned and if so assign CH1 groups
        if (CH3_mol_df.shape[0] > 0) and hsqc.CH3.sum() > 0:
            #  set the CH1 to True where hsqc.numprotons < 0
            hsqc.loc[hsqc[g.NUMPROTONS] < 0, g.CH1] = True
            hsqc.loc[hsqc[g.NUMPROTONS] < 0, g.NUMPROTONS] = 1
            return

        # if no CH3 groups in expected molecule assign all CH3CH1 groups to CH1
        if CH3_mol_df.shape[0] == 0:

            hsqc.loc[CH3CH1_hsqc_df.index, g.CH1] = True
            hsqc.loc[CH3CH1_hsqc_df.index, g.NUMPROTONS] = 1
            return

        # if no CH1 groups in expected molecule assign all CH3CH1 groups to CH3
        elif CH1_mol_df.shape[0] == 0:
            hsqc.loc[CH3CH1_hsqc_df.index, g.CH3] = True
            hsqc.loc[CH3CH1_hsqc_df.index, g.NUMPROTONS] = 3
            return

        #  if not all CH3CH1 peaks are picked

        #  check if we think we have symmetry in the expected molecule
        if (
            CH3CH1_sym_mol_df.shape[0] < CH3CH1_mol_df.shape[0]
            and CH3CH1_hsqc_df.shape[0] < CH3CH1_sym_mol_df.shape[0]
        ):

            # loop through the CH3CH1_hsqc_df and try to match with CH3CH1_mol_df
            CH3CH1_sym_mol_df = CH3CH1_sym_mol_df[~CH3CH1_sym_mol_df.picked]
            for idx, row in CH3CH1_hsqc_df.iterrows():
                # find the closest match in the CH3CH1_mol_df
                closest_match = CH3CH1_sym_mol_df.iloc[
                    (CH3CH1_sym_mol_df[g.PPM] - row.f1_ppm).abs().argsort()[:1]
                ]
                if not closest_match.empty:
                    # update the hsqc dataframe with the closest match
                    hsqc.loc[row.name, g.NUMPROTONS] = closest_match.totalNumHs.values[
                        0
                    ]
                    hsqc.loc[row.name, g.CH3] = closest_match[g.CH3].values[0]
                    hsqc.loc[row.name, g.CH1] = closest_match[g.CH1].values[0]

                    CH3CH1_sym_mol_df.loc[closest_match.index, "picked"] = True
                    CH3CH1_sym_mol_df = CH3CH1_sym_mol_df[~CH3CH1_sym_mol_df.picked]

        else:

            # we have both CH3 and CH1 groups in the expected molecule

            # split the CH3CH1 based on ppm value above and below 67 ppm
            # CH3 groups expected to be below 67 ppm

            CH3CH1_hsqc_df_lessthan_67 = CH3CH1_hsqc_df[CH3CH1_hsqc_df.f1_ppm < g.CH1_CH3_PPM_BOUNDARY]
            CH3CH1_hsqc_df_morethan_67 = CH3CH1_hsqc_df[CH3CH1_hsqc_df.f1_ppm >= g.CH1_CH3_PPM_BOUNDARY]

            #  label the CH3CH1 groups above 67 ppm as CH1
            hsqc.loc[CH3CH1_hsqc_df_morethan_67.index, g.CH1] = True
            hsqc.loc[CH3CH1_hsqc_df_morethan_67.index, g.NUMPROTONS] = 1

            # split the expected molecule CH3CH1 groups based on 67 ppm
            # CH3 groups expected to be below 67 ppm
            CH3CH1_mol_df_lessthan_67 = CH3CH1_mol_df[CH3CH1_mol_df.ppm < g.CH1_CH3_PPM_BOUNDARY]
            CH3CH1_mol_df_morethan_67 = CH3CH1_mol_df[CH3CH1_mol_df.ppm >= g.CH1_CH3_PPM_BOUNDARY]

            CH3_mol_df_lessthan_67 = CH3CH1_mol_df_lessthan_67[
                CH3CH1_mol_df_lessthan_67.CH3
            ]
            CH1_mol_df_lessthan_67 = CH3CH1_mol_df_lessthan_67[
                CH3CH1_mol_df_lessthan_67.CH1
            ]

            # if there are no CH1 groups below 67 ppm in the expected molecule then we can set the hsqc CH3CH1 groups to CH3
            if CH1_mol_df_lessthan_67.shape[0] == 0:
                hsqc.loc[CH3CH1_hsqc_df_lessthan_67.index, g.CH3] = True
                hsqc.loc[CH3CH1_hsqc_df_lessthan_67.index, g.NUMPROTONS] = 3

            # check the numbers
            elif CH3CH1_hsqc_df.shape[0] == CH3CH1_mol_df.shape[0]:
                for idx, row in CH3_mol_df.iterrows():
                    # find the closest match in the hsqc dataframe
                    # and update the numProtons column to 3
                    closest_match = CH3CH1_hsqc_df.iloc[
                        (CH3CH1_hsqc_df[g.F1_PPM] - row[g.PPM]).abs().argsort()[:1]
                    ]
                    hsqc.loc[closest_match.index, g.NUMPROTONS] = 3
                    hsqc.loc[closest_match.index, g.CH3] = True
                    CH3CH1_hsqc_df.drop(closest_match.index, inplace=True)

                for idx, row in CH1_mol_df.iterrows():
                    # find the closest match in the hsqc dataframe
                    # and update the numProtons column to 1
                    closest_match = CH3CH1_hsqc_df.iloc[
                        (CH3CH1_hsqc_df[g.F1_PPM] - row[g.PPM]).abs().argsort()[:1]
                    ]
                    hsqc.loc[closest_match.index, g.NUMPROTONS] = 1
                    hsqc.loc[closest_match.index, g.CH1] = True
                    CH3CH1_hsqc_df.drop(closest_match.index, inplace=True)

            elif CH3CH1_hsqc_df.shape[0] == CH3CH1_sym_mol_df.shape[0]:
                for idx, row in CH3_sym_mol_df.iterrows():
                    # find the closest match in the hsqc dataframe
                    # and update the numProtons column to 3
                    closest_match = CH3CH1_hsqc_df.iloc[
                        (CH3CH1_hsqc_df[g.F1_PPM] - row[g.PPM]).abs().argsort()[:1]
                    ]
                    hsqc.loc[closest_match.index, g.NUMPROTONS] = 3
                    hsqc.loc[closest_match.index, g.CH3] = True
                    CH3CH1_hsqc_df.drop(closest_match.index, inplace=True)

                for idx, row in CH1_sym_mol_df.iterrows():
                    # find the closest match in the hsqc dataframe
                    # and update the numProtons column to 1
                    closest_match = CH3CH1_hsqc_df.iloc[
                        (CH3CH1_hsqc_df[g.F1_PPM] - row[g.PPM]).abs().argsort()[:1]
                    ]
                    hsqc.loc[closest_match.index, g.NUMPROTONS] = 1
                    hsqc.loc[closest_match.index, g.CH1] = True
                    CH3CH1_hsqc_df.drop(closest_match.index, inplace=True)

            elif (
                CH3CH1_mol_df_morethan_67.shape[0]
                == CH3CH1_hsqc_df_morethan_67.shape[0]
            ) and (CH3CH1_mol_df_morethan_67.shape[0] > 0):
                # then match up CH1 and CH3s base on ranking ppm values

                # sort the CH3CH1_hsqc_df_lessthan_67 by f1_ppm
                CH3CH1_hsqc_df_lessthan_67 = CH3CH1_hsqc_df_lessthan_67.sort_values(
                    by=[g.F1_PPM]
                )
                CH3CH1_mol_df_lessthan_67 = CH3CH1_mol_df_lessthan_67.sort_values(
                    by=[g.PPM]
                )
                CH3CH1_sym_mol_df_lessthan_67 = CH3CH1_sym_mol_df[
                    CH3CH1_sym_mol_df.ppm < g.CH1_CH3_PPM_BOUNDARY
                ].sort_values(by=[g.PPM])

                mol_idx = CH3CH1_mol_df_lessthan_67.index
                mol_sym_idx = CH3CH1_sym_mol_df_lessthan_67.index
                hsqc_idx = CH3CH1_hsqc_df_lessthan_67.index

                if len(hsqc_idx) == len(mol_idx):
                    hsqc.loc[hsqc_idx, g.NUMPROTONS] = CH3CH1_mol_df_lessthan_67.loc[
                        mol_idx, g.NUMPROTONS
                    ].values
                    hsqc.loc[hsqc[g.NUMPROTONS] == 3, g.CH3] = True
                    hsqc.loc[hsqc[g.NUMPROTONS] == 1, g.CH1] = True
                elif len(hsqc_idx) == len(mol_sym_idx):
                    hsqc.loc[hsqc_idx, g.NUMPROTONS] = CH3CH1_mol_df_lessthan_67.loc[
                        mol_sym_idx, g.NUMPROTONS
                    ].values
                    hsqc.loc[hsqc[g.NUMPROTONS] == 3, g.CH3] = True
                    hsqc.loc[hsqc[g.NUMPROTONS] == 1, g.CH1] = True
                else:
                    self.fail("CH3/CH1 assignment failed: HSQC counts do not match expected molecule")

            # elif num_CH3CH1_hsqc < CH3CH1_mol_df.shape[0]:
            #     # attempt to match up CH3 and CH1 based on ppm values
            elif CH3CH1_hsqc_df.shape[0] < CH3CH1_mol_df.shape[0]:

                # loop through the CH3CH1_hsqc_df and try to match with CH3CH1_mol_df
                CH3CH1_mol_df = CH3CH1_mol_df[~CH3CH1_mol_df.picked]
                for idx, row in CH3CH1_hsqc_df.iterrows():
                    # find the closest match in the CH3CH1_mol_df
                    closest_match = CH3CH1_mol_df.iloc[
                        (CH3CH1_mol_df[g.PPM] - row.f1_ppm).abs().argsort()[:1]
                    ]
                    if not closest_match.empty:
                        # update the hsqc dataframe with the closest match
                        hsqc.loc[row.name, g.NUMPROTONS] = (
                            closest_match.totalNumHs.values[0]
                        )
                        hsqc.loc[row.name, g.CH3] = closest_match.CH3.values[0]
                        hsqc.loc[row.name, g.CH1] = closest_match.CH1.values[0]
                        # mark the closest match as picked in the CH3CH1_mol_df

                        CH3CH1_mol_df.loc[closest_match.index, "picked"] = True
                        CH3CH1_mol_df = CH3CH1_mol_df[~CH3CH1_mol_df.picked]
            else:
                self.fail("CH3/CH1 assignment failed: closest-match fallback exhausted")

        logger.debug(f"error_code after CH3/CH1 assign: {self.nmrsolution_error_code}")

        if not self.nmrsolution_failed:
            # updated integral and f2_integral columns based on numProtons
            hsqc[g.INTEGRAL] = hsqc[g.NUMPROTONS]
            hsqc[g.F2_INTEGRAL] = hsqc[g.NUMPROTONS]
            hsqc[g.ATTACHED_PROTONS] = hsqc[g.NUMPROTONS]
            # set the integral to negative if CH2 columns is True
            hsqc.loc[hsqc[g.CH2], g.INTEGRAL] = (
                np.abs(hsqc.loc[hsqc[g.CH2], g.INTEGRAL].values) * -1
            )
            hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL] = (
                np.abs(hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL].values) * -1
            )

    def assign_CH3_CH1_in_HSQC_using_H1(self) -> None:
        """
        Assigns CH3 and CH1 group information in the HSQC DataFrame using the H1 DataFrame.

        This function matches and labels CH3 and CH1 groups in the HSQC data based on the number of CH3 groups in the H1 data,
        updating the number of protons and group flags accordingly.

        Returns:
            None
        """
        h1 = self.h1
        hsqc = self.hsqc

        num_CH3_in_H1 = h1[h1.numProtons == 3].shape[0]

        if (num_CH3_in_H1 == self.expected_molecule.num_CH3_carbon_atoms) or (
            num_CH3_in_H1 == self.expected_molecule.num_sym_CH3_carbon_atoms
        ):
            for index, row in h1[h1.numProtons == 3].iterrows():
                hsqc_rows = hsqc[hsqc.f2_ppm == row.ppm]
                if hsqc_rows.shape[0] == 1:
                    idx = hsqc_rows.index[0]
                    hsqc.loc[idx, g.CH3] = True
                    hsqc.loc[idx, g.NUMPROTONS] = 3
                else:
                    self.fail("Unexpected state while assigning HSQC CH3 protons using H1 data source")

            # now assign the rest of the -1 numProtons in HSQC to 1 and update CH1 flag in HSQC
            hsqc.loc[hsqc[g.NUMPROTONS] == -1, g.NUMPROTONS] = 1
            hsqc.loc[hsqc[g.NUMPROTONS] == 1, g.CH1] = True

        hsqc[g.ATTACHED_PROTONS] = hsqc[g.NUMPROTONS]
        hsqc[g.F2_INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.INTEGRAL] = hsqc[g.NUMPROTONS]
        #  set the integral to negative if CH2 columns is True
        # set the integral to negative if CH2 columns is True
        hsqc.loc[hsqc[g.CH2], g.INTEGRAL] = (
            np.abs(hsqc.loc[hsqc[g.CH2], g.INTEGRAL].values) * -1
        )
        hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL] = (
            np.abs(hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL].values) * -1
        )
    def assign_CH3_CH2_CH1_in_HSQC_using_Assignments(self) -> None:
        """
        Assigns CH3, CH2, and CH1 group information in the HSQC DataFrame using the Annotation column.

        This function labels CH3, CH2, and CH1 groups in the HSQC data based on the Annotation values and intensity,
        sets the number of protons, and updates related columns for integrals and attached protons.
        """

        hsqc = self.hsqc

        hsqc[g.NUMPROTONS] = -1

        #  check if all Assignments in the column are "" then just return

        # set column CH2 to True if intensity < 0
        hsqc.loc[hsqc.intensity < 0, g.CH2] = True

        hsqc.loc[hsqc["Annotation"] == g.CH3, g.CH3] = True
        hsqc.loc[hsqc["Annotation"] == g.CH2, g.CH2] = True
        hsqc.loc[hsqc["Annotation"] == g.CH1, g.CH1] = True

        # Mark rows resolved by an explicit mnova annotation as genuine
        # evidence, per-row. This is what lets attempt_assignment_CH3_CH2_CH1_
        # to_C13_table keep an annotated CH1 (or CH3) row matched strictly
        # within its own type, even when other -- unannotated -- rows in the
        # same solution require CH3/CH1 pooling.
        hsqc.loc[
            hsqc["Annotation"].isin([g.CH3, g.CH2, g.CH1]), "evidence_based"
        ] = True

        # set CH3CH1 (still-ambiguous CH3-or-CH1) to true only for rows with
        # NO explicit annotation at all. Rows already resolved to CH3 or CH1
        # by the user's mnova annotation must never be marked ambiguous again,
        # otherwise later fallback steps (H1 / ExpectedMolecule heuristics)
        # will treat them as fair game and can overwrite the user's evidence.
        still_unresolved = (~hsqc[g.CH2]) & (~hsqc[g.CH3]) & (~hsqc[g.CH1])
        hsqc.loc[still_unresolved, g.CH3CH1] = True

        hsqc.loc[hsqc[g.CH3], g.NUMPROTONS] = 3
        hsqc.loc[hsqc[g.CH2], g.NUMPROTONS] = 2
        hsqc.loc[hsqc[g.CH1], g.NUMPROTONS] = 1

        # set the integral, attached_protons and f2_integral
        hsqc[g.F2_INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.ATTACHED_PROTONS] = hsqc[g.NUMPROTONS]
        hsqc[g.F2_INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.INTEGRAL] = hsqc[g.NUMPROTONS]

        #  set the integral to negative if CH2 columns is True
        hsqc.loc[hsqc[g.CH2], g.INTEGRAL] = (
            np.abs(hsqc.loc[hsqc[g.CH2], g.INTEGRAL].values) * -1
        )
        hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL] = (
            np.abs(hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL].values) * -1
        )

    def assign_CH3_CH2_CH1_in_HSQC_using_DoubleDept(self) -> None:
        """
        Assigns CH1 group information in the HSQC DataFrame using Double DEPT
        experiment data (CH3 is confirmed, not re-derived, here -- see below).

        This function labels CH1 groups in the HSQC data based on what wasn't
        already resolved to CH3 by the Double DEPT CH3-only experiment, sets
        the number of protons, and updates related columns for integrals and
        attached protons.
        """

        hsqc = self.hsqc
        ddept_ch3_only_df = self.ddept_ch3_only_df

        # NOTE: deliberately NOT resetting hsqc[NUMPROTONS] = -1 here as the
        # original code did. That blanket reset would silently discard
        # genuine evidence from an earlier, higher-priority chain step (e.g.
        # explicit mnova Annotations) every time a DoubleDEPT experiment
        # happens to be present. Rows not yet resolved are already -1.

        # set CH3CH1 (still-ambiguous CH3-or-CH1) to true only for rows that
        # are not already resolved to CH3 or CH1 by an earlier step. See the
        # matching comment in assign_CH3_CH2_CH1_in_HSQC_using_Assignments.
        still_unresolved = (~hsqc[g.CH2]) & (~hsqc[g.CH3]) & (~hsqc[g.CH1])
        hsqc.loc[still_unresolved, g.CH3CH1] = True

        if not ddept_ch3_only_df.empty:
            # CH3 is NOT (re-)matched here. init_CH_CH3_HSQC_from_DDEPT_CH3_only
            # already did that, earlier in init_class_from_json, using
            # self.ddept_ch3_only -- the properly tolerance-snapped working
            # copy (self.snap() against self.c13, same reference list HSQC's
            # own F1 values were snapped against). That gives exact-value
            # agreement for a genuine match without ever forcing one.
            #
            # The previous version of this function instead re-derived CH3
            # itself, right here, via "closest remaining HSQC row, however
            # far away" with no tolerance check of any kind -- worse than
            # even the old pdf()==0 gate elsewhere in this file, since there
            # was no boundary at all. Whenever a DDEPT peak had no genuine
            # HSQC partner (a spurious pick, or an HSQC peak not yet picked),
            # that unconditional search still always found *something* and
            # mislabeled it CH3, silently overwriting what should have been
            # a CH1. Simply reading the already-correct self.hsqc[CH3] fixes
            # this: a DDEPT peak with no real match leaves CH3 False on every
            # row, and every still-ambiguous row falls through to CH1 (or the
            # later H1/ExpectedMolecule chain steps) as it should.
            CH3CH1_hsqc_df = hsqc[hsqc[g.CH3CH1]]
            CH1_hsqc_df = CH3CH1_hsqc_df[~CH3CH1_hsqc_df[g.CH3]]
            # a carbon whose DDEPT peak was excluded is undecided, not CH1:
            # leave it CH3CH1 for the later H1 / ExpectedMolecule steps
            undecided = self._ddept_undecided_carbons()
            if undecided:
                keep = ~CH1_hsqc_df[g.F1_PPM].astype(float).apply(
                    lambda v: any(np.isclose(v, u, rtol=0, atol=1e-6) for u in undecided)
                )
                CH1_hsqc_df = CH1_hsqc_df[keep]
            hsqc.loc[CH1_hsqc_df.index, g.CH1] = True

            # DoubleDEPT is a genuine-evidence tier (see the priority order
            # in assign_CH3_CH2_CH1_overall's docstring), same as explicit
            # mnova Annotations. Mark rows it resolved accordingly so they
            # too are protected from later CH3/CH1 pooling.
            hsqc.loc[hsqc[g.CH3], "evidence_based"] = True
            hsqc.loc[CH1_hsqc_df.index, "evidence_based"] = True

        # set the numprotons for CH3 CH2 and CH1 of self.hsqc
        hsqc.loc[hsqc[g.CH3], g.NUMPROTONS] = 3
        hsqc.loc[hsqc[g.CH2], g.NUMPROTONS] = 2
        hsqc.loc[hsqc[g.CH1], g.NUMPROTONS] = 1

        # set the integral, attached_protons and f2_integral
        hsqc[g.F2_INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.ATTACHED_PROTONS] = hsqc[g.NUMPROTONS]
        hsqc[g.F2_INTEGRAL] = hsqc[g.NUMPROTONS]
        hsqc[g.INTEGRAL] = hsqc[g.NUMPROTONS]

        #  set the integral to negative if CH2 columns is True
        hsqc.loc[hsqc[g.CH2], g.INTEGRAL] = (
            np.abs(hsqc.loc[hsqc[g.CH2], g.INTEGRAL].values) * -1
        )
        hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL] = (
            np.abs(hsqc.loc[hsqc[g.CH2], g.F2_INTEGRAL].values) * -1
        )

    def init_class_from_json(self) -> Union[Tuple[bool, str], Tuple[bool, str, int]]:
        """
        Initializes the class instance from a JSON configuration and sets up all experiment dataframes.

        This function loads and processes all relevant NMR experiment data, sets up molecule and experiment attributes,
        and returns a tuple indicating success and a status message or error code if initialization fails.

        Returns:
            tuple: (success, message) where success is a boolean indicating if initialization succeeded,
                   and message is a string or error code describing the result.
        """

        # finally create rdkit molecule from smiles string
        self.dbe = self.expected_molecule.dbe
        self.elements = self.expected_molecule.elements
        self.png = self.expected_molecule.png
        # reconstruct moleculeAtomsStr from elements
        self.moleculeAtomsStr = CalcMolFormula(self.expected_molecule.mol)

        # check what experiments are present
        self.check_what_experiments_are_present()

        # check if hsqc is present
        if not "HSQC" in self.available_experiments:
            self.fail("HSQC data missing")
            return False, self.nmrsolution_error_message, self.nmrsolution_error_code

        # create short views of the dataframes
        hsqc_not_empty, return_message = self.check_hsqc_df_not_empty()

        if self.hsqc.empty:
            self.fail("HSQC data missing")
            return False, return_message, self.nmrsolution_error_code

        # find CH2 groups in hsqc_df
        self.hsqc.loc[self.hsqc.intensity < 0, g.CH2] = True
        unique_idxs, unique_ch2s = self.find_and_group_CH2s(self.hsqc)

        # replace hsqc CH2 values in f1_ppm of HSQC
        for idx, ch2 in zip(unique_idxs, unique_ch2s):
            self.hsqc.loc[idx, g.F1_PPM] = np.mean(ch2)

        # count how many unique CH2 groups are in the hsqc dataframe
        # create missing dataframes
        self.c13_df, self.c13_from_hsqc = self.init_c13_from_hsqc_and_hmbc()

        self.h1_df = self.init_h1_from_pureshift()

        self.pureshift_df = self.init_pureshift_from_h1()

        (
            self.h1_df,
            self.pureshift_df,
        ) = self.init_h1_and_pureshift_from_c13_hsqc_hmbc_cosy()

        self.c13_from_hsqc = True

        c13_not_empty, return_message = self.check_c13_not_empty()
        if not c13_not_empty:
            return False, return_message

        h1_pureshift_not_empty, return_message = self.check_h1_pureshift_not_empty()
        if not h1_pureshift_not_empty:
            return False, return_message

        # check if integral column was missing from h1_df, if so replace integral values by using hsqc
        self.numCarbonGroups = self.c13.shape[0]
        self.numProtonGroups = self.h1.shape[0]

        self.symmetric_molecule = False
        if self.elements["C"] > 0 and self.elements["C"] > self.numCarbonGroups:
            self.symmetric_molecule = True

        self.c13["attached_protons"] = 0
        self.c13["ppmH1s"] = None

        self.hsqc["f1_i"] = 0
        self.hsqc["f2_i"] = 0
        self.hsqc["f2p_i"] = 0
        self.hsqc["f1C_i"] = ""
        self.hsqc["f2H_i"] = ""
        self.hsqc["f2Cp_i"] = ""
        self.hsqc["f2p_ppm"] = 0.0

        # only rows still active after the earlier f2-vs-hsqc check feed the
        # working hmbc table here -- an already-excluded row doesn't get a
        # second chance to re-enter via this stage's own (differently
        # referenced) snap/check below
        self.hmbc = self.active_rows(self.hmbc_df)[
            _keep_jason_id(self.hmbc_df, [g.F1_PPM, g.F2_PPM, g.INTENSITY])
        ].copy()
        self.hmbc["f2p_ppm"] = 0.0
        self.hmbc["f1_i"] = 0
        self.hmbc["f2_i"] = 0
        self.hmbc["f2p_i"] = 0

        self.pureshift = self.pureshift_df.copy()

        self.cosy = self.cosy_df[
            _keep_jason_id(self.cosy_df, [g.F1_PPM, g.F2_PPM, g.INTENSITY])
        ].copy()
        self.cosy = self.cosy.assign(f1_i=lambda x: 0)
        self.cosy = self.cosy.assign(f1p_i=lambda x: 0)
        self.cosy = self.cosy.assign(f2_i=lambda x: 0)
        self.cosy = self.cosy.assign(f2p_i=lambda x: 0)

        self.cosy = self.cosy.assign(f1p_ppm=lambda x: np.nan)
        self.cosy = self.cosy.assign(f2p_ppm=lambda x: np.nan)

        # f1H_i	f2H_i	f1Cp_i	f2Cp_i
        self.cosy["f1H_i"] = ""
        self.cosy["f2H_i"] = ""
        self.cosy["f1Cp_i"] = ""
        self.cosy["f2Cp_i"] = ""

        self.c13["max_bonds"] = 4

        self.h1[g.INTEGRAL] = self.h1_df[g.INTEGRAL]
        self.h1[g.NUMPROTONS] = self.h1_df[g.NUMPROTONS]
        self.h1[g.J_COUPLING_CLASS] = self.h1_df[g.J_COUPLING_CLASS]
        self.h1[g.J_COUPLING_VALS] = self.h1_df[g.J_COUPLING_VALS]
        # self.h1["range"] = self.h1_df["range"]
        # tidy up chemical shift values by replacing cosy, hsqc and hmbc picked peaks with values from c13ppm and h1ppm dataframes

        # HMBC. No separate exact_ppm_values branch needed -- self.snap()
        # already handles that internally.
        self.hmbc = self.snap(
            self.hmbc,
            self.c13.ppm.tolist(),
            g.F1_PPM,
            self.problemdata_json.carbonSeparation,
            detect_ambiguity=True,
        )
        self.hmbc = self.snap(
            self.hmbc,
            self.h1.ppm.tolist(),
            g.F2_PPM,
            self.problemdata_json.protonSeparation,
            detect_ambiguity=True,
            proton_dim=True,
            spectrum_label="HMBC",
        )

        self.hmbc = self.mark_excluded_rows(
            self.hmbc,
            self.hmbc[g.F1_PPM + "_ambiguous"],
            self._ambiguous_reason(self.hmbc, g.F1_PPM, "carbon"),
        )
        self.hmbc = self.mark_excluded_rows(
            self.hmbc,
            self.hmbc[g.F1_PPM + "_prob"] == 0,
            "no carbon within tolerance",
        )
        self.hmbc = self.mark_excluded_rows(
            self.hmbc,
            self.hmbc[g.F2_PPM + "_ambiguous"],
            self._ambiguous_reason(self.hmbc, g.F2_PPM, "proton"),
        )
        self.hmbc = self.mark_excluded_rows(
            self.hmbc,
            self.hmbc[g.F2_PPM + "_prob"] == 0,
            "no proton within tolerance",
        )

        # self.hmbc_all keeps every row (used and excluded alike) for
        # reporting; self.hmbc itself stays filtered to active rows only,
        # matching its previous (post-drop) shape, so every existing
        # consumer of self.hmbc elsewhere in this file is unaffected
        self.hmbc_all = self.hmbc
        self.hmbc = self.active_rows(self.hmbc)



        # HSQC. No separate exact_ppm_values branch needed here either.
        self.hsqc = self.snap(
            self.hsqc,
            self.c13.ppm.tolist(),
            g.F1_PPM,
            self.problemdata_json.carbonSeparation,
        )
        self.hsqc = self.snap(
            self.hsqc,
            self.h1.ppm.tolist(),
            g.F2_PPM,
            self.problemdata_json.protonSeparation,
        )

        # tidy up cosy H1 shifts. Checked against self.hsqc's own proton
        # set specifically, not the broader self.h1 list -- self.h1 is
        # normally built from HSQC's own F2 column anyway, so this is a
        # no-op in the common case; it only matters when an H1_1D/pureshift
        # dataset was submitted alongside HSQC, since that can broaden
        # self.h1 with protons (e.g. exchangeable OH/NH) HSQC never showed.
        # A COSY correlation should only count if both protons are ones
        # HSQC has already shown to be attached to a carbon.
        self.cosy = self.snap(
            self.cosy,
            self.hsqc[g.F2_PPM].tolist(),
            g.F1_PPM,
            self.problemdata_json.protonSeparation,
            detect_ambiguity=True,
            proton_dim=True,
            spectrum_label="COSY",
        )
        self.cosy = self.snap(
            self.cosy,
            self.hsqc[g.F2_PPM].tolist(),
            g.F2_PPM,
            self.problemdata_json.protonSeparation,
            detect_ambiguity=True,
            proton_dim=True,
            spectrum_label="COSY",
        )

        # ambiguous rows first (own reason, naming the candidates), then
        # the plain not-found case -- see the HMBC F2 check above for why
        self.cosy = self.mark_excluded_rows(
            self.cosy,
            self.cosy[g.F1_PPM + "_ambiguous"],
            self._ambiguous_reason(self.cosy, g.F1_PPM, "proton"),
        )
        self.cosy = self.mark_excluded_rows(
            self.cosy,
            self.cosy[g.F2_PPM + "_ambiguous"],
            self._ambiguous_reason(self.cosy, g.F2_PPM, "proton"),
        )

        # mark (do not drop) rows where a proton is not connected
        # directly to carbon within tolerance -- kept for reporting,
        # excluded from the solution graph
        self.cosy = self.mark_excluded_rows(
            self.cosy,
            self.cosy.f1_ppm_prob == 0,
            "no proton within tolerance",
        )
        self.cosy = self.mark_excluded_rows(
            self.cosy,
            self.cosy.f2_ppm_prob == 0,
            "no proton within tolerance",
        )

        # self.cosy_all keeps every row for reporting; self.cosy itself
        # stays filtered to active rows only, matching its previous
        # (post-drop) shape
        self.cosy_all = self.cosy
        self.cosy = self.active_rows(self.cosy)



        # add index columns to h1
        self.h1["label"] = ["H" + str(i) for i in self.h1.index]
        self.h1["f1H_i"] = ["H" + str(i) for i in self.h1.index]
        self.h1["f2H_i"] = ["H" + str(i) for i in self.h1.index]
        self.h1["f1_i"] = self.h1.index
        self.h1["f2_i"] = self.h1.index

        # add lookup dicts for dataframe h1
        self.H1ppmH1label = dict(zip(self.h1.ppm, self.h1.label))
        self.H1labelH1ppm = dict(zip(self.h1.label, self.h1.ppm))

        self.H1indexH1label = dict(zip(self.h1.index, self.h1.label))
        self.H1labelH1index = dict(zip(self.h1.label, self.h1.index))

        self.H1ppmH1index = dict(zip(self.h1.ppm, self.h1.index))
        self.H1indexH1ppm = dict(zip(self.h1.index, self.h1.ppm))

        # add index columns to c13
        self.c13["label"] = ["C" + str(i) for i in self.c13.index]
        self.c13["f2C_i"] = ["C" + str(i) for i in self.c13.index]
        self.c13["f1C_i"] = ["C" + str(i) for i in self.c13.index]
        self.c13["f1_i"] = self.c13.index
        self.c13["f2_i"] = self.c13.index

        # add lookup dicts for dataframe c13
        self.C13ppmC13label = dict(zip(self.c13.ppm, self.c13.label))
        self.C13labelC13ppm = dict(zip(self.c13.label, self.c13.ppm))

        self.C13indexC13label = dict(zip(self.c13.index, self.c13.label))
        self.C13labelC13index = dict(zip(self.c13.label, self.c13.index))

        self.C13ppmC13index = dict(zip(self.c13.ppm, self.c13.index))
        self.C13indexC13ppm = dict(zip(self.h1.index, self.c13.ppm))

        # add index columns to hsqc
        for i in self.hsqc.index:
            logger.debug(f"Indexing HSQC row: {i}")
            self.hsqc.loc[i, "f2_i"] = self.H1ppmH1index[self.hsqc.loc[i, g.F2_PPM]]
            self.hsqc.loc[i, "f2H_i"] = self.H1ppmH1label[self.hsqc.loc[i, g.F2_PPM]]
            self.hsqc.loc[i, "f1_i"] = self.C13ppmC13index[self.hsqc.loc[i, g.F1_PPM]]
            self.hsqc.loc[i, "f1C_i"] = self.C13ppmC13label[self.hsqc.loc[i, g.F1_PPM]]
            self.hsqc.loc[i, "f2Cp_i"] = self.C13ppmC13label[self.hsqc.loc[i, g.F1_PPM]]

        self.hsqc["f2p_i"] = self.hsqc["f1_i"]
        self.hsqc["f2p_ppm"] = self.hsqc[g.F1_PPM]

        # add lookup dicts for hsqc
        self.hsqcH1ppmC13index = dict(zip(self.hsqc[g.F2_PPM], self.hsqc.f2p_i))
        self.hsqcH1ppmC13label = dict(zip(self.hsqc[g.F2_PPM], self.hsqc.f2Cp_i))
        self.hsqcH1ppmC13ppm = dict(zip(self.hsqc[g.F2_PPM], self.hsqc.f2p_ppm))

        self.hsqcH1indexC13index = dict(zip(self.hsqc.f2_i, self.hsqc.f2p_i))
        self.hsqcH1indexC13ppm = dict(zip(self.hsqc.f2_i, self.hsqc.f2p_ppm))
        self.hsqcH1indexC13label = dict(zip(self.hsqc.f2_i, self.hsqc.f2Cp_i))

        self.hsqcH1labelC13label = dict(zip(self.hsqc.f2H_i, self.hsqc.f1C_i))
        self.hsqcH1labelC13index = dict(zip(self.hsqc.f2H_i, self.hsqc.f1_i))
        self.hsqcH1labelC13ppm = dict(zip(self.hsqc.f2H_i, self.hsqc[g.F1_PPM]))

        # Snap ppm values and add index columns for downstream edge
        # building. No separate exact_ppm_values branch needed --
        # tidyup_hsqc_clipcosy's own self.snap() calls handle that.
        self.hsqc_clipcosy = self.tidyup_hsqc_clipcosy(
            self.hsqc_clipcosy_df
        )

        # mark (do not drop) rows whose carbon or proton isn't genuinely
        # within tolerance of HSQC's own values -- kept for reporting,
        # excluded from the solution graph. Ambiguous rows first (own
        # reason, naming the candidates), then the plain not-found case.
        self.hsqc_clipcosy = self.mark_excluded_rows(
            self.hsqc_clipcosy,
            self.hsqc_clipcosy[g.F1_PPM + "_ambiguous"],
            self._ambiguous_reason(self.hsqc_clipcosy, g.F1_PPM, "carbon"),
        )
        self.hsqc_clipcosy = self.mark_excluded_rows(
            self.hsqc_clipcosy,
            self.hsqc_clipcosy[g.F1_PPM + "_prob"] == 0,
            "no carbon within tolerance",
        )
        self.hsqc_clipcosy = self.mark_excluded_rows(
            self.hsqc_clipcosy,
            self.hsqc_clipcosy[g.F2_PPM + "_ambiguous"],
            self._ambiguous_reason(self.hsqc_clipcosy, g.F2_PPM, "proton"),
        )
        self.hsqc_clipcosy = self.mark_excluded_rows(
            self.hsqc_clipcosy,
            self.hsqc_clipcosy[g.F2_PPM + "_prob"] == 0,
            "no proton within tolerance",
        )

        # self.hsqc_clipcosy_all keeps every row (used and excluded alike)
        # for reporting; self.hsqc_clipcosy itself stays filtered to active
        # rows only before process_hsqc_clipcosy's F1/F2 swap and index/
        # label lookups below, so an excluded row's original values aren't
        # further transformed
        self.hsqc_clipcosy_all = self.hsqc_clipcosy
        self.hsqc_clipcosy = self.active_rows(self.hsqc_clipcosy)

        self.hsqc_clipcosy = self.process_hsqc_clipcosy(self.hsqc_clipcosy, self.hsqc)
        # loguru.logger.debug(f"hsqc_clipcosy\n{self.hsqc_clipcosy}")
        # loguru.logger.debug(f"hsqc\n{self.hsqc}")

        # process ddept_ch3_only
        self.ddept_ch3_only = self.ddept_ch3_only_df.copy()

        # No separate exact_ppm_values branch needed -- self.snap() already
        # handles that internally.
        self.ddept_ch3_only = self.snap(
            self.ddept_ch3_only,
            self.c13[g.PPM],
            g.F1_PPM,
            self.problemdata_json.carbonSeparation,
            detect_ambiguity=True,
        )
        self.ddept_ch3_only = self.snap(
            self.ddept_ch3_only,
            self.h1[g.PPM],
            g.F2_PPM,
            self.problemdata_json.protonSeparation,
            detect_ambiguity=True,
            proton_dim=True,
            spectrum_label="DDEPTCH3ONLY",
        )
        self.ddept_ch3_only = self._resolve_ddept_proton_ambiguity_by_carbon(
            self.ddept_ch3_only
        )

        # mark (do not drop) rows that couldn't be matched -- ambiguous
        # first (own reason, naming the candidates), then the plain
        # not-found case
        self.ddept_ch3_only = self.mark_excluded_rows(
            self.ddept_ch3_only,
            self.ddept_ch3_only[g.F1_PPM + "_ambiguous"],
            self._ambiguous_reason(self.ddept_ch3_only, g.F1_PPM, "carbon"),
        )
        self.ddept_ch3_only = self.mark_excluded_rows(
            self.ddept_ch3_only,
            self.ddept_ch3_only[g.F1_PPM + "_prob"] == 0,
            "no carbon within tolerance",
        )
        self.ddept_ch3_only = self.mark_excluded_rows(
            self.ddept_ch3_only,
            self.ddept_ch3_only[g.F2_PPM + "_ambiguous"],
            self._ambiguous_reason(self.ddept_ch3_only, g.F2_PPM, "proton"),
        )
        self.ddept_ch3_only = self.mark_excluded_rows(
            self.ddept_ch3_only,
            self.ddept_ch3_only[g.F2_PPM + "_prob"] == 0,
            "no proton within tolerance",
        )

        # self.ddept_ch3_only_all keeps every row (used and excluded alike)
        # for reporting; self.ddept_ch3_only itself stays filtered to
        # active rows only before process_ddept_ch3_only's index/label
        # lookups below, so an excluded row's original values aren't
        # further transformed, and an ambiguous/excluded DDEPT peak can no
        # longer force a CH3 call in init_CH_CH3_HSQC_from_DDEPT_CH3_only
        self.ddept_ch3_only_all = self.ddept_ch3_only
        self.ddept_ch3_only = self.active_rows(self.ddept_ch3_only)

        self.ddept_ch3_only = self.process_ddept_ch3_only(
            self.ddept_ch3_only, self.hsqc
        )
        # loguru.logger.debug(f"ddept_ch3_only\n{self.ddept_ch3_only}")

        # add index columns to cosy
        # fill in cosy dataframe
        for hppm in self.h1.ppm:
            self.cosy.loc[self.cosy[self.cosy.f1_ppm == hppm].index, "f1_i"] = (
                self.H1ppmH1index.get(hppm)
            )
            self.cosy.loc[self.cosy[self.cosy.f2_ppm == hppm].index, "f2_i"] = (
                self.H1ppmH1index.get(hppm)
            )

            self.cosy.loc[self.cosy[self.cosy.f1_ppm == hppm].index, "f1p_i"] = (
                self.hsqcH1ppmC13index.get(hppm)
            )
            self.cosy.loc[self.cosy[self.cosy.f2_ppm == hppm].index, "f2p_i"] = (
                self.hsqcH1ppmC13index.get(hppm)
            )

            self.cosy.loc[self.cosy[self.cosy.f1_ppm == hppm].index, "f1p_ppm"] = (
                self.hsqcH1ppmC13ppm.get(hppm)
            )
            self.cosy.loc[self.cosy[self.cosy.f2_ppm == hppm].index, "f2p_ppm"] = (
                self.hsqcH1ppmC13ppm.get(hppm)
            )

            self.cosy.loc[self.cosy[self.cosy.f1_ppm == hppm].index, "f1H_i"] = (
                self.H1ppmH1label.get(hppm)
            )
            self.cosy.loc[self.cosy[self.cosy.f2_ppm == hppm].index, "f2H_i"] = (
                self.H1ppmH1label.get(hppm)
            )

            self.cosy.loc[self.cosy[self.cosy.f1_ppm == hppm].index, "f1Cp_i"] = (
                self.hsqcH1ppmC13label.get(hppm)
            )
            self.cosy.loc[self.cosy[self.cosy.f2_ppm == hppm].index, "f2Cp_i"] = (
                self.hsqcH1ppmC13label.get(hppm)
            )

        # combine cosy and hsqc_clipcosy dataframes
        self.cosy = self.process_and_merge_cosy_dfs(self.hsqc_clipcosy, self.cosy)

        self.init_CH_CH3_HSQC_from_DDEPT_CH3_only()

        # add index columns to hmbc
        self.hmbc["f1C_i"] = ""
        self.hmbc["f2H_i"] = ""
        self.hmbc["f2Cp_i"] = ""

        # fill in hmbc dataframe
        for i in self.hmbc.index:
            logger.debug(
                f"HMBC row {i}: f2_ppm={self.hmbc.loc[i, 'f2_ppm']}, "
                f"hsqc_C13={self.hsqcH1ppmC13ppm.get(self.hmbc.loc[i, 'f2_ppm'])}"
            )
            self.hmbc.loc[i, "f2p_ppm"] = float(
                self.hsqcH1ppmC13ppm.get(self.hmbc.loc[i, g.F2_PPM])
            )
            self.hmbc.loc[i, "f2p_i"] = int(
                self.hsqcH1ppmC13index.get(self.hmbc.loc[i, g.F2_PPM])
            )

            self.hmbc.loc[i, "f2_i"] = self.H1ppmH1index.get(self.hmbc.loc[i, g.F2_PPM])
            self.hmbc.loc[i, "f1_i"] = self.C13ppmC13index.get(
                self.hmbc.loc[i, g.F1_PPM]
            )

            self.hmbc.loc[i, "f1C_i"] = self.C13ppmC13label.get(
                self.hmbc.loc[i, g.F1_PPM]
            )
            self.hmbc.loc[i, "f2H_i"] = self.H1ppmH1label.get(
                self.hmbc.loc[i, g.F2_PPM]
            )
            self.hmbc.loc[i, "f2Cp_i"] = self.hsqcH1ppmC13label.get(
                self.hmbc.loc[i, g.F2_PPM]
            )

        # add f1p_ppm and f1p_i columns to self.h1 based on hsqc dataframe
        self.h1["f1p_ppm"] = -1e6
        self.h1["f1p_i"] = -1

        for i in self.h1.index:
            f2_ppm = self.h1.loc[i, g.PPM]
            if self.hsqc[self.hsqc.f2_ppm == f2_ppm].empty:
                self.h1.loc[i, "f1p_ppm"] = -1e6
                self.h1.loc[i, "f1p_i"] = -1
                break

            self.h1.loc[i, "f1p_ppm"] = self.hsqc[
                self.hsqc[g.F2_PPM] == f2_ppm
            ].f1_ppm.values[0]
            self.h1.loc[i, "f1p_i"] = self.hsqc[self.hsqc[g.F2_PPM] == f2_ppm].f1_i.values[
                0
            ]

        # check if h1 contains any -1e6 values in f1p_ppm and if so return false and error message
        if (self.h1["f1p_ppm"] == -1e6).any():
            self.fail(f"Misalignment between 1D-proton and HSQC values around {f2_ppm:.4f} ppm — please check both spectra for alignment")
            return False, self.nmrsolution_error_message

        return True, "ok"

    def process_and_merge_cosy_dfs(
        self, df: pd.DataFrame, cosy: pd.DataFrame
    ) -> pd.DataFrame:
        """
        Merges two COSY DataFrames, aligning columns and removing duplicate cross-peaks.

        This function drops columns from the first DataFrame that are not present in the second,
        concatenates both DataFrames, and removes duplicate rows based on the 'f1_ppm' and 'f2_ppm' columns.

        Args:
            df (pd.DataFrame): The first COSY DataFrame to merge.
            cosy (pd.DataFrame): The second COSY DataFrame to merge.

        Returns:
            pd.DataFrame: The merged COSY DataFrame with duplicates removed.
        """
        # Remove columns in df that are not in the cosy dataframe
        df = df.drop(columns=set(df.columns).difference(set(cosy.columns)))

        # Exclude frames that are entirely empty or all-NA before concat
        # to avoid a pandas FutureWarning about dtype inference behaviour.
        frames = [f for f in [cosy, df] if not f.empty and not f.isna().all(axis=None)]
        if not frames:
            return cosy.iloc[0:0].copy()  # empty frame with correct columns
        cosy_all = pd.concat(frames, axis=0, ignore_index=True)

        # Remove duplicate rows
        cosy_all = cosy_all.drop_duplicates(subset=[g.F1_PPM, g.F2_PPM], keep="first")

        return cosy_all

    def _resolve_ddept_proton_ambiguity_by_carbon(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        A DDEPT-CH3-only peak is a (carbon, proton) pair, but its proton is
        snapped against the whole proton list, on its own. When two
        different carbons carry protons at almost the same shift (menthyl
        anthranilate: CH3 C9 at 22.08/0.9545 and the axial H of CH2 C4 at
        34.36/0.9539, 0.4 Hz apart) the proton test calls the peak ambiguous
        and the CH3 is lost, although its carbon is unambiguous.

        For each row whose proton is ambiguous but whose carbon matched one
        value cleanly, keep only the HSQC protons on that carbon. If exactly
        one of the two contending protons belongs to that carbon, the peak
        is resolved onto it. Rows with an ambiguous or missing carbon, and
        rows where both (or neither) candidates sit on the carbon, are left
        as they were.
        """
        amb_col = g.F2_PPM + "_ambiguous"
        if df.empty or amb_col not in df.columns:
            return df
        cand_col = g.F2_PPM + "_ambiguous_candidates"
        f1_amb = g.F1_PPM + "_ambiguous"
        for idx in df.index[df[amb_col].astype(bool)]:
            if df.loc[idx, g.F1_PPM + "_prob"] == 0:
                continue
            if f1_amb in df.columns and bool(df.loc[idx, f1_amb]):
                continue
            c_ppm = df.loc[idx, g.F1_PPM]
            own = self.hsqc.loc[
                np.isclose(self.hsqc[g.F1_PPM].astype(float), c_ppm, rtol=0, atol=1e-6),
                g.F2_PPM,
            ].astype(float).tolist()
            cands = list(df.at[idx, cand_col])
            on_carbon = [c for c in cands if any(np.isclose(c, o, rtol=0, atol=1e-6) for o in own)]
            if len(on_carbon) != 1:
                continue
            df.loc[idx, g.F2_PPM] = on_carbon[0]
            df.at[idx, amb_col] = False
            df.at[idx, cand_col] = []
            df.loc[idx, g.F2_PPM + "_prob"] = 1.0
            logger.info(
                f"DDEPTCH3ONLY peak {c_ppm:.4f}/{df.loc[idx, g.F2_PPM + '_orig']:.4f}: "
                f"proton ambiguity {cands} resolved by its carbon -> {on_carbon[0]:.4f}"
            )
        return df

    def _ddept_undecided_carbons(self) -> list:
        """Carbons that a DDEPT-CH3-only peak matched cleanly but whose peak
        was then excluded (e.g. ambiguous proton). Such a carbon may well be
        a CH3, so it must not be called CH1 from the DDEPT's silence."""
        df = getattr(self, "ddept_ch3_only_all", None)
        if df is None or df.empty or g.USED_IN_SOLUTION not in df.columns:
            return []
        if g.F1_PPM + "_prob" not in df.columns:
            return []
        excl = df[~df[g.USED_IN_SOLUTION].astype(bool) & (df[g.F1_PPM + "_prob"] == 1.0)]
        f1_amb = g.F1_PPM + "_ambiguous"
        if f1_amb in excl.columns:
            excl = excl[~excl[f1_amb].astype(bool)]
        return excl[g.F1_PPM].astype(float).tolist()

    def process_ddept_ch3_only(
        self, df: pd.DataFrame, hsqc: pd.DataFrame
    ) -> pd.DataFrame:
        """
        Adds index and group information to the DDEPT CH3-only DataFrame using corresponding indices from the HSQC DataFrame.

        This function populates the DDEPT CH3-only DataFrame with index columns and group assignments by matching chemical shifts to the HSQC DataFrame.

        Args:
            df (pd.DataFrame): The DDEPT CH3-only DataFrame to process.
            hsqc (pd.DataFrame): The HSQC DataFrame used for index and group assignment.

        Returns:
            pd.DataFrame: The processed DDEPT CH3-only DataFrame with added indices and group columns.
        """
        if df.empty:
            return df
        df["f1_i"] = 0
        df["f2_i"] = 0
        df["f2p_i"] = 0
        df["f2p_ppm"] = 0.0

        df["f2H_i"] = ""

        df["f1C_i"] = ""
        df["f2Cp_i"] = ""
        df[g.INTEGRAL] = 3
        df[g.NUMPROTONS] = 3
        df[g.CH3] = True
        df[g.CH3CH1] = True
        df[g.CH2] = False

        for f2_ppm, f1_ppm, f2p_ppm, f2p_i, f1_i, f2_i in zip(
            hsqc.f2_ppm, hsqc.f1_ppm, hsqc.f2p_ppm, hsqc.f2p_i, hsqc.f1_i, hsqc.f2_i
        ):
            df.loc[df.f1_ppm == f1_ppm, "f1_i"] = f1_i
            df.loc[df.f2_ppm == f2_ppm, "f2_i"] = f2_i
            df.loc[df.f2_ppm == f2_ppm, "f2p_ppm"] = f2p_ppm
            df.loc[df.f2_ppm == f2_ppm, "f2p_i"] = f2p_i
            df.loc[df.f2_ppm == f2_ppm, "f2Cp_i"] = f"C{f2p_i}"
            df.loc[df.f2_ppm == f2_ppm, "f2H_i"] = f"H{f2_i}"

            df.loc[df.f2_ppm == f2_ppm, "f1H_i"] = f"H{f2_i}"
            df.loc[df.f1_ppm == f1_ppm, "f1C_i"] = f"C{f1_i}"

        return df

    def tidyup_hsqc_clipcosy(
        self,
        hsqc_clipcosy_df: pd.DataFrame,
    ) -> pd.DataFrame:
        """
        Cleans and aligns the HSQC-CLIP-COSY DataFrame by filtering for negative intensity crosspeaks and adjusting ppm values.

        This function filters the input DataFrame for negative intensity values, then aligns the chemical shift columns to HSQC's own values.

        Checked against self.hsqc's own F1/F2 values specifically, not the
        broader self.c13/self.h1 lists -- self.c13 can include quaternary
        carbons pulled in via HMBC that HSQC never shows, and a CLIP-COSY
        correlation should only count if the carbon side is one HSQC has
        already shown to be protonated.

        Args:
            hsqc_clipcosy_df (pd.DataFrame): The HSQC-CLIP-COSY DataFrame to tidy.

        Returns:
            pd.DataFrame: The tidied HSQC-CLIP-COSY DataFrame with aligned ppm values.
        """

        # Filter the dataframe for intensity < 0
        hsqc_clipcosy = hsqc_clipcosy_df[hsqc_clipcosy_df.intensity < 0].copy()

        # Tidy up ppm values. No separate exact_ppm_values branch needed --
        # self.snap() already handles that internally.
        hsqc_clipcosy = self.snap(
            hsqc_clipcosy,
            self.hsqc[g.F1_PPM].tolist(),
            g.F1_PPM,
            self.problemdata_json.carbonSeparation,
            detect_ambiguity=True,
        )
        hsqc_clipcosy = self.snap(
            hsqc_clipcosy,
            self.hsqc[g.F2_PPM].tolist(),
            g.F2_PPM,
            self.problemdata_json.protonSeparation,
            detect_ambiguity=True,
            proton_dim=True,
            spectrum_label="HSQC_CLIPCOSY",
        )

        return hsqc_clipcosy

    def process_hsqc_clipcosy(
        self, df: pd.DataFrame, hsqc: pd.DataFrame
    ) -> pd.DataFrame:
        """
        Adds index and group information to the HSQC-CLIP-COSY DataFrame using corresponding indices from the HSQC DataFrame.

        This function populates the HSQC-CLIP-COSY DataFrame with index columns and group assignments by matching chemical shifts to the HSQC DataFrame.

        Args:
            df (pd.DataFrame): The HSQC-CLIP-COSY DataFrame to process.
            hsqc (pd.DataFrame): The HSQC DataFrame used for index and group assignment.

        Returns:
            pd.DataFrame: The processed HSQC-CLIP-COSY DataFrame with added indices and group columns.
        """
        if df.empty:
            return df
        ## adds indices to the hsqc_clipcosy dataframe using corresponding indices from hsqc dataframe
        df["f1_i"] = 0
        df["f1p_i"] = 0
        df["f2_i"] = 0
        df["f2p_i"] = 0
        df["f2p_ppm"] = 0.0

        df["f1H_i"] = ""
        df["f2H_i"] = ""

        df["f1Cp_i"] = ""
        df["f2Cp_i"] = ""
        # df["signaltype"] = "compound"

        # copy f1_ppm column to f1p_ppm
        df["f1p_ppm"] = df[g.F1_PPM]

        for f2_ppm, f1_ppm, f2p_ppm, f2p_i, f1_i, f2_i in zip(
            hsqc.f2_ppm, hsqc.f1_ppm, hsqc.f2p_ppm, hsqc.f2p_i, hsqc.f1_i, hsqc.f2_i
        ):
            df.loc[df[g.F1_PPM] == f1_ppm, g.F1_PPM] = f2_ppm
            df.loc[df[g.F2_PPM] == f2_ppm, "f2_i"] = f2_i
            df.loc[df[g.F2_PPM] == f2_ppm, "f2p_i"] = f2p_i
            df.loc[df[g.F2_PPM] == f2_ppm, "f2p_ppm"] = f2p_ppm
            df.loc[df[g.F2_PPM] == f2_ppm, "f2Cp_i"] = f"C{f2p_i}"
            df.loc[df[g.F2_PPM] == f2_ppm, "f2H_i"] = f"H{f2_i}"

            df.loc[df[g.F1_PPM] == f2_ppm, "f1_i"] = f2_i
            df.loc[df[g.F1_PPM] == f2_ppm, "f1p_i"] = f2p_i
            df.loc[df[g.F1_PPM] == f2_ppm, "f1H_i"] = f"H{f2_i}"
            df.loc[df[g.F1_PPM] == f2_ppm, "f1Cp_i"] = f"C{f2p_i}"

        return df


    # ── Tier-1 helpers ────────────────────────────────────────────────────────

    def fail(self, message: str, code: int = 401) -> tuple[str, int]:
        """Mark the solution as failed, log the error, and return (message, code).

        Callers that return void after failing::

            self.fail("reason")
            return

        Callers that propagate (message, code) to the Flask route::

            return self.fail("reason")
        """
        self.nmrsolution_failed = True
        self.nmrsolution_error_message = message
        self.nmrsolution_error_code = code
        logger.error(f"[{code}] {message}")
        return message, code

    def snap(
        self,
        df: pd.DataFrame,
        refs,
        col: str,
        tol: float,
        detect_ambiguity: bool = False,
        proton_dim: bool = False,
        spectrum_label: str = None,
    ) -> pd.DataFrame:
        """Snap a ppm column to the nearest canonical reference values.

        proton_dim: set for the proton dimension of the correlating spectra
        (HMBC, COSY, HSQC-CLIPCOSY, DDEPT-CH3-only). Their values are tested
        against the reference list: if at least g.SNAPPED_FRACTION of them
        sit exactly on a reference value, the spectrum was snapped (Mnova
        snap tools or the peak refinement), so this column is matched
        exactly -- within half a digital point of the coarser spectrum
        (g.EXACT_TOL_POINTS, floor g.EXACT_TOL_FLOOR_HZ), so picks a fraction of a
        Hz off are still matched -- and a value not on a reference (e.g. an OH/NH
        HMBC peak) is excluded instead of being moved onto a nearby proton.
        Otherwise (unsnapped picks: Bruker/JEOL/NMRium, database downloads,
        picking without a 13C or pureshift) the normal window is used.
        In the unsnapped case, if the export carries the metadata (sw_Hz,
        spectral_size, specfrequency) for spectrum_label and the HSQC, the
        window is resolution-based (core/tolerance.py: a few digital points of
        the coarser spectrum, with a floor in Hz) instead of the fixed
        separation x EFFECTIVE_TOLERANCE_MULTIPLIER.
        The ambiguity margin is kept in all cases.

        In *exact_ppm_values* mode this still runs through the same
        tidyup_ppm_values machinery, but with a tolerance of 0.0 -- i.e. a
        value is only treated as matched if it's genuinely, exactly present
        in refs. Exact mode asserts that peak-picking already guaranteed
        every coordinate lines up exactly across experiments, but that's a
        claim about how the data *should* look, not a guarantee about any
        one row -- a belt-and-braces check still catches the case it's
        meant to (e.g. a real OH/NH HMBC correlation, whose proton was never
        going to appear in HSQC regardless of how carefully everything else
        was pre-snapped). A row that doesn't hold up gets excluded via the
        normal mark_excluded_rows path elsewhere, not silently waved through.

        detect_ambiguity: passed straight through to tidyup_ppm_values --
        see its docstring. Used for the correlating spectra (HMBC, COSY,
        HSQC-CLIPCOSY, DDEPT-CH3-only), never for HSQC's own snap.
        """
        exact = self.exact_ppm_values
        if proton_dim and not exact and len(df):
            ref_set = set(np.asarray(refs, dtype=float).tolist())
            vals = df[col].astype(float)
            frac = float(vals.isin(ref_set).mean())
            exact = frac >= g.SNAPPED_FRACTION
            if not hasattr(self, "snap_decisions"):
                self.snap_decisions = []
            self.snap_decisions.append(
                {"column": col, "n": int(len(vals)), "on_reference": round(frac, 3),
                 "mode": "exact" if exact else "window"}
            )
            logger.info(f"snap {col}: {frac:.0%} of {len(vals)} values on reference -> "
                        f"{'exact' if exact else 'window'} matching")
        if exact:
            # Proton dimension: "exact" still allows half a digital point of the
            # coarser spectrum (floor g.EXACT_TOL_FLOOR_HZ). Picks made separately in
            # each spectrum (e.g. hand-picked aromatic HMBC peaks) can sit a fraction
            # of a Hz off the HSQC proton; a resolved neighbouring proton can never be
            # that close, so this cannot move a peak onto the wrong proton.
            exact_tol = 0.0
            if proton_dim:
                exact_tol = None
                if spectrum_label:
                    doc = getattr(self.problemdata_json, "json_data", None)
                    dim = 0 if col == g.F1_PPM else 1
                    exact_tol = tolerance.match_tolerance_ppm(
                        doc, spectrum_label, dim,
                        n_points=g.EXACT_TOL_POINTS, floor_hz=g.EXACT_TOL_FLOOR_HZ)
                if exact_tol is None:
                    exact_tol = g.EXACT_TOL_FALLBACK_PPM
                if getattr(self, "snap_decisions", None):
                    self.snap_decisions[-1].update(
                        {"spectrum": spectrum_label, "tolerance_ppm": round(exact_tol, 6)})
                logger.info(f"snap {spectrum_label} {col}: exact matching within "
                            f"{exact_tol:.5f} ppm")
            # within_tolerance() multiplies by EFFECTIVE_TOLERANCE_MULTIPLIER,
            # so divide here to get exactly exact_tol as the acceptance window
            return self.tidyup_ppm_values(
                df, refs, col, ppm_tolerance=exact_tol / g.EFFECTIVE_TOLERANCE_MULTIPLIER,
                detect_ambiguity=detect_ambiguity, ambiguity_margin=tol,
            )
        if proton_dim and spectrum_label:
            doc = getattr(self.problemdata_json, "json_data", None)
            dim = 0 if col == g.F1_PPM else 1
            tol_ppm = tolerance.match_tolerance_ppm(doc, spectrum_label, dim)
            if tol_ppm is not None:
                if getattr(self, "snap_decisions", None):
                    self.snap_decisions[-1].update(
                        {"spectrum": spectrum_label, "mode": "resolution",
                         "tolerance_ppm": round(tol_ppm, 5)})
                logger.info(f"snap {spectrum_label} {col}: resolution-based window "
                            f"{tol_ppm:.4f} ppm")
                # within_tolerance() multiplies by EFFECTIVE_TOLERANCE_MULTIPLIER,
                # so divide here to get exactly tol_ppm as the acceptance window
                return self.tidyup_ppm_values(
                    df, refs, col,
                    ppm_tolerance=tol_ppm / g.EFFECTIVE_TOLERANCE_MULTIPLIER,
                    detect_ambiguity=detect_ambiguity, ambiguity_margin=tol,
                )
        return self.tidyup_ppm_values(
            df, refs, col, ppm_tolerance=tol, detect_ambiguity=detect_ambiguity
        )

    # ── End Tier-1 helpers ────────────────────────────────────────────────────
    def find_nearest(self, array: list[float], value: float) -> float:
        """
        Finds the value in the array that is closest to the specified target value.

        This function returns the array element with the smallest absolute difference to the given value.

        Args:
            array (list[float]): The list or array of float values to search.
            value (float): The target value to find the nearest neighbor for.

        Returns:
            float: The value from the array that is closest to the target value.
        """
        array = np.asarray(array)
        idx = (np.abs(array - value)).argmin()
        return array[idx]


def copy_over_values_c13_all_to_hetero2D(
    df: pd.DataFrame, c13_all: pd.DataFrame
) -> pd.DataFrame:
    """
    Copies atom and symmetry information from the c13_all DataFrame to the heteronuclear 2D DataFrame.

    This function adds columns for atom indices, symmetry indices, atom numbers, and coordinates to the input DataFrame,
    and populates them by matching chemical shift values (ppm) with those in the c13_all DataFrame.

    Args:
        df (pd.DataFrame): The heteronuclear 2D DataFrame to update.
        c13_all (pd.DataFrame): The C13 DataFrame containing atom and symmetry information.

    Returns:
        pd.DataFrame: The updated heteronuclear 2D DataFrame with copied atom and symmetry values.
    """

    if df.empty:
        columns = list(df.columns)
        columns.append(g.F1_ATOMIDX)
        columns.append(g.F1_SYM_ATOMIDX)
        columns.append(g.F1_ATOMNUMBER)
        columns.append(g.F1_SYM_ATOMNUMBER)
        columns.append(g.F1_X)
        columns.append(g.F1_Y)
        columns.append(g.F2_ATOMIDX)
        columns.append(g.F2_SYM_ATOMIDX)
        columns.append(g.F2_ATOMNUMBER)
        columns.append(g.F2_SYM_ATOMNUMBER)
        columns.append(g.F2_X)
        columns.append(g.F2_Y)
        df = pd.DataFrame(columns=columns)
        return df

    df[g.F1_ATOMIDX] = None
    df[g.F1_SYM_ATOMIDX] = None
    df[g.F1_ATOMNUMBER] = None
    df[g.F1_SYM_ATOMNUMBER] = None
    df[g.F1_X] = None
    df[g.F1_Y] = None
    df[g.F2_ATOMIDX] = None
    df[g.F2_SYM_ATOMIDX] = None
    df[g.F2_ATOMNUMBER] = None
    df[g.F2_SYM_ATOMNUMBER] = None
    df[g.F2_X] = None
    df[g.F2_Y] = None

    for idx, row in c13_all.iterrows():
        c13_ppm = row[g.PPM]
        f1_idx = df[df[g.F1_PPM] == c13_ppm].index
        for ii in f1_idx:
            df.loc[ii, g.F1_ATOMIDX] = row[g.ATOMIDX]
            df.at[ii, g.F1_SYM_ATOMIDX] = row[g.SYM_ATOMIDX]
            df.at[ii, g.F1_ATOMNUMBER] = row[g.ATOMNUMBER]
            df.at[ii, g.F1_X] = row[g.X]
            df.at[ii, g.F1_Y] = row[g.Y]

        f2p_idx = (df[df[g.F2P_PPM] == c13_ppm]).index.tolist()
        for ii in f2p_idx:
            df.at[ii, g.F2_ATOMIDX] = row[g.ATOMIDX]
            df.at[ii, g.F2_SYM_ATOMIDX] = row[g.SYM_ATOMIDX]
            df.at[ii, g.F2_ATOMNUMBER] = row[g.ATOMNUMBER]
            df.at[ii, g.F2_X] = row[g.X]
            df.at[ii, g.F2_Y] = row[g.Y]

    return df


def copy_over_values_c13_all_to_homo2D(df, c13_all):
    """
    Copy over values from c13_all to hmbc dataframe
    """
    if df.empty:
        columns = list(df.columns)
        columns.append(g.F1_ATOMIDX)
        columns.append(g.F1_SYM_ATOMIDX)
        columns.append(g.F1_ATOMNUMBER)
        columns.append(g.F1_SYM_ATOMNUMBER)
        columns.append(g.F1_X)
        columns.append(g.F1_Y)
        columns.append(g.F2_ATOMIDX)
        columns.append(g.F2_SYM_ATOMIDX)
        columns.append(g.F2_ATOMNUMBER)
        columns.append(g.F2_SYM_ATOMNUMBER)
        columns.append(g.F2_X)
        columns.append(g.F2_Y)
        df = pd.DataFrame(columns=columns)
        return df
    for idx, row in c13_all.iterrows():
        c13_ppm = row[g.PPM]
        f1_idx = df[df[g.F1P_PPM] == c13_ppm].index
        for ii in f1_idx:
            df.loc[ii, g.F1_ATOMIDX] = row[g.ATOMIDX]
            df.loc[ii, g.F1_SYM_ATOMIDX] = row[g.SYM_ATOMIDX]
            df.loc[ii, g.F1_ATOMNUMBER] = row[g.ATOMNUMBER]
            df.loc[ii, g.F1_SYM_ATOMNUMBER] = row[g.SYM_ATOMNUMBER]
            df.loc[ii, g.F1_X] = row[g.X]
            df.loc[ii, g.F1_Y] = row[g.Y]

        f2p_idx = df[df[g.F2P_PPM] == c13_ppm].index
        for ii in f2p_idx:
            df.loc[ii, g.F2_ATOMIDX] = row[g.ATOMIDX]
            df.loc[ii, g.F2_SYM_ATOMIDX] = row[g.SYM_ATOMIDX]
            df.loc[ii, g.F2_ATOMNUMBER] = row[g.ATOMNUMBER]
            df.loc[ii, g.F2_SYM_ATOMNUMBER] = row[g.SYM_ATOMNUMBER]
            df.loc[ii, g.F2_X] = row[g.X]
            df.loc[ii, g.F2_Y] = row[g.Y]

    return df


def create_network_graph(c13: pd.DataFrame, h1: pd.DataFrame) -> nx.Graph:
    """
    Creates a molecular network graph from C13 and H1 DataFrames.

    This function generates a NetworkX graph where each node represents an atom from the C13 and H1 data,
    with node attributes for chemical properties and coordinates. Proton ppm values are also added to the corresponding nodes.

    Args:
        c13 (pd.DataFrame): DataFrame containing C13 atom information.
        h1 (pd.DataFrame): DataFrame containing H1 atom information.

    Returns:
        nx.Graph: A NetworkX graph with nodes for each atom in the input DataFrames.
    """

    # create nodes of graph
    G2 = nx.Graph()

    for (
        i,
        ppm,
        ppm_calculated,
        numProtons,
        atomNumber,
        iupacLabel,
        jcouplingVals,
        jcouplingClass,
        x,
        y,
    ) in zip(
        c13.atom_idx,
        c13.f1_ppm,
        c13.ppm_calculated,
        c13.numProtons,
        c13.atomNumber,
        c13.iupacLabel,
        c13.jCouplingVals,
        c13.jCouplingClass,
        c13.x,
        c13.y,
    ):
        idx = int(i)
        # iupacLabel = iupacLabel.replace("\'", "\\'")
        G2.add_node(idx)
        G2.nodes[idx]["symbol"] = "C"
        # check if the atomNumber is a numeric value string

        if isinstance(atomNumber, (int, float)):
            G2.nodes[idx][g.ATOMNUMBER] = int(atomNumber)
        elif isinstance(atomNumber, str):
            if atomNumber.isnumeric():
                G2.nodes[idx][g.ATOMNUMBER] = int(atomNumber)
            else:
                G2.nodes[idx][g.ATOMNUMBER] = atomNumber
        G2.nodes[idx][g.PPM] = ppm
        G2.nodes[idx][g.PPM_CALCULATED] = ppm_calculated
        G2.nodes[idx][g.NUMPROTONS] = numProtons
        G2.nodes[idx][g.IUPAC_LABEL] = iupacLabel
        G2.nodes[idx][g.J_COUPLING_VALS] = jcouplingVals
        G2.nodes[idx][g.J_COUPLING_CLASS] = jcouplingClass
        G2.nodes[idx][g.X] = x
        G2.nodes[idx][g.Y] = y

    # Add proton ppm information to the graph nodes
    for c in h1.atom_idx.unique():
        idx = c
        G2.nodes[idx][g.H1_PPM] = list(h1[h1.atom_idx == c].ppm.values)

    return G2


def assign_jcouplings(df1: pd.DataFrame, df2: pd.DataFrame) -> pd.DataFrame:
    """
    Assigns J-coupling values and classes from one DataFrame to another based on matching indices.

    This function sorts both input DataFrames by chemical shift, then copies J-coupling values and classes
    from the second DataFrame to the first, provided the DataFrames are of equal length and contain the necessary columns.

    Args:
        df1 (pd.DataFrame): The DataFrame to which J-coupling values and classes will be assigned.
        df2 (pd.DataFrame): The DataFrame providing J-coupling values and classes.

    Returns:
        pd.DataFrame: The updated DataFrame with assigned J-coupling values and classes.
    """
    # check if h1_1d is the same length as h1 and proceed
    if len(df1) != len(df2):
        return df1

    # sort the dataframes by ppm in descending order
    if (g.PPM not in df1.columns) and (g.F2_PPM not in df1.columns):
        return df1

    if (g.PPM not in df2.columns) and (g.F2_PPM not in df2.columns):
        return df1

    if g.PPM in df1.columns:
        df1 = df1.sort_values(by=[g.PPM], ascending=False).reset_index(drop=True)
    elif g.F2_PPM in df1.columns:
        df1 = df1.sort_values(by=[g.F2_PPM], ascending=False).reset_index(drop=True)

    if g.PPM in df2.columns:
        df2 = df2.sort_values(by=[g.PPM], ascending=False).reset_index(drop=True)
    elif g.F2_PPM in df2.columns:
        df2 = df2.sort_values(by=[g.F2_PPM], ascending=False).reset_index(drop=True)

    if g.J_COUPLING_VALS not in df2.columns:
        df1[g.J_COUPLING_VALS] = ""
        df1[g.J_COUPLING_CLASS] = ""
    else:
        df1[g.J_COUPLING_VALS] = df2[g.J_COUPLING_VALS].values
        df1[g.J_COUPLING_CLASS] = df2[g.J_COUPLING_CLASS].values

    return df1


def assign_jcouplings_to_c13(c13: pd.DataFrame, hsqc: pd.DataFrame) -> pd.DataFrame:
    """
    Assigns J-coupling values and classes from the HSQC DataFrame to the C13 DataFrame based on atom indices.

    This function initializes J-coupling columns in the C13 DataFrame and populates them by matching atom indices
    with those in the HSQC DataFrame, copying over the corresponding J-coupling values and classes.

    Args:
        c13 (pd.DataFrame): The C13 DataFrame to update with J-coupling information.
        hsqc (pd.DataFrame): The HSQC DataFrame containing J-coupling values and classes.

    Returns:
        pd.DataFrame: The updated C13 DataFrame with assigned J-coupling values and classes.
    """

    c13[g.J_COUPLING_CLASS] = ""
    c13[g.J_COUPLING_VALS] = ""

    if (g.J_COUPLING_VALS not in hsqc.columns) or (g.J_COUPLING_CLASS not in hsqc.columns):
        return c13
    for hsqc_idx, row in hsqc.iterrows():
        # find the row in c13 with the same atom_idx
        c13_rows = c13[c13.atom_idx == row[g.F1_ATOMIDX]]
        c13_idx = c13_rows.index
        c13.loc[c13_idx, g.J_COUPLING_VALS] = row[g.J_COUPLING_VALS]
        c13.loc[c13_idx, g.J_COUPLING_CLASS] = row[g.J_COUPLING_CLASS]

    return c13


def create_cosy_combinations(cosy: pd.DataFrame, h1: pd.DataFrame) -> dict:
    """
    Generates all possible COSY cross-peak combinations between pairs of protons.

    This function creates a dictionary mapping each unique pair of proton chemical shifts (ppm)
    to all possible atom and symmetry index combinations, including their coordinates, based on the input COSY and H1 DataFrames.

    Args:
        cosy (pd.DataFrame): The COSY DataFrame containing cross-peak information.
        h1 (pd.DataFrame): The H1 DataFrame containing atom and coordinate information.

    Returns:
        dict: A dictionary where keys are (f1_ppm, f2_ppm) tuples and values are lists of possible atom/symmetry/coordinate combinations.
    """
    cosy_combinations = {}
    for i, row in cosy.iterrows():
        # find the rows in h1 that have the same ppm vaslue as the f1_ppm value in the row

        cosy_node = [row.f1_ppm, row.f2_ppm]
        cosy_node.sort()
        f1_ppm = cosy_node[0]
        f2_ppm = cosy_node[1]

        cosy_combinations[(f1_ppm, f2_ppm)] = []

        df1 = h1[h1.ppm == f1_ppm]
        df2 = h1[h1.ppm == f2_ppm]

        for j, row1 in df1.iterrows():
            for k, row2 in df2.iterrows():
                cosy_combinations[(f1_ppm, f2_ppm)].append(
                    (
                        row1.atom_idx,
                        row2.atom_idx,
                        row1.sym_atom_idx,
                        row2.sym_atom_idx,
                        ((row1.x, row1.y), (row2.x, row2.y)),
                    )
                )

    return cosy_combinations


def remove_duplicate_cosy_combinations(cosy_combinations: dict) -> dict:
    """
    Removes duplicate COSY cross-peak combinations that represent intersecting edges in groups of four.

    This function filters out intersecting COSY edge combinations from the input dictionary, retaining only non-intersecting pairs
    for each key. If a group contains four combinations, only non-intersecting pairs are kept; otherwise, all combinations are retained.

    Args:
        cosy_combinations (dict): A dictionary of COSY cross-peak combinations.

    Returns:
        dict: A filtered dictionary with duplicate or intersecting COSY combinations removed.
    """
    # remove any cosy edges that cross in groups of 4
    keep = {}

    for k, v in cosy_combinations.items():
        keep[k] = []
        if len(v) == 4:
            for ipos in itertools.combinations([0, 1, 2, 3], 2):
                if do_intersect(
                    v[ipos[0]][-1][0],
                    v[ipos[0]][-1][1],
                    v[ipos[1]][-1][0],
                    v[ipos[1]][-1][1],
                ):
                    continue
                else:
                    # keep the combination
                    keep[k].append(v[ipos[0]])
                    keep[k].append(v[ipos[1]])
        else:
            keep[k] = v

    return keep


def create_clipcosy_combinations(cosy: pd.DataFrame, h1: pd.DataFrame) -> dict:
    """
    Generates all possible CLIP-COSY cross-peak combinations between pairs of protons.

    This function creates a dictionary mapping each unique pair of proton chemical shifts (ppm)
    to all possible atom and symmetry index combinations, including their coordinates, based on the input CLIP-COSY and H1 DataFrames.

    Args:
        cosy (pd.DataFrame): The CLIP-COSY DataFrame containing cross-peak information.
        h1 (pd.DataFrame): The H1 DataFrame containing atom and coordinate information.

    Returns:
        dict: A dictionary where keys are (f1_ppm, f2_ppm) tuples and values are lists of possible atom/symmetry/coordinate combinations.
    """
    cosy_combinations = {}
    for i, row in cosy.iterrows():
        # find the rows in h1 that have the same ppm vaslue as the f1_ppm value in the row
        cosy_node = [row.f1_ppm, row.f2_ppm]
        cosy_node.sort()
        f1_ppm = cosy_node[0]
        f2_ppm = cosy_node[1]  # hopefully after sorting this is still the C13 ppm value

        cosy_combinations[(f1_ppm, f2_ppm)] = []

        df1 = h1[h1.ppm == f1_ppm]
        df2 = h1[h1.f1_ppm == f2_ppm]

        for j, row1 in df1.iterrows():
            for k, row2 in df2.iterrows():
                cosy_combinations[(f1_ppm, f2_ppm)].append(
                    (
                        row1.atom_idx,
                        row2.atom_idx,
                        row1.sym_atom_idx,
                        row2.sym_atom_idx,
                        ((row1.x, row1.y), (row2.x, row2.y)),
                    )
                )

    return cosy_combinations


def add_cosy_edges_to_graph(G2: nx.Graph, keep: dict) -> nx.Graph:
    """
    Adds COSY edges to the molecular network graph based on provided combinations.

    This function iterates through the provided dictionary of COSY combinations and adds edges
    between nodes in the graph, marking each edge with a 'cosy' attribute set to True.

    Args:
        G2 (nx.Graph): The molecular network graph to update.
        keep (dict): A dictionary of COSY combinations to add as edges.

    Returns:
        nx.Graph: The updated graph with COSY edges added.
    """

    # add cosy edges to graph
    for k, v in keep.items():
        for vv in v:
            node1 = int(vv[0])
            node2 = int(vv[1])
            if G2.has_edge(node1, node2):
                # set cosy attribute to True
                G2.get_edge_data(node1, node2)[g.COSY] = True
            else:
                G2.add_edge(node1, node2)
                # set cosy attribute to True
                G2.get_edge_data(node1, node2)[g.COSY] = True

    return G2


def add_clipcosy_edges_to_graph(G2: nx.Graph, keep: dict) -> nx.Graph:
    """
    Adds CLIP-COSY edges to the molecular network graph based on provided combinations.

    This function iterates through the provided dictionary of CLIP-COSY combinations and adds edges
    between nodes in the graph, marking each edge with a 'cosy' attribute set to True.

    Args:
        G2 (nx.Graph): The molecular network graph to update.
        keep (dict): A dictionary of CLIP-COSY combinations to add as edges.

    Returns:
        nx.Graph: The updated graph with CLIP-COSY edges added.
    """

    # add cosy edges to graph
    for k, v in keep.items():
        for vv in v:
            node1 = int(vv[0])
            node2 = int(vv[1])
            if G2.has_edge(node1, node2):
                # set cosy attribute to True
                G2.get_edge_data(node1, node2)[g.COSY] = True
            else:
                G2.add_edge(node1, node2)
                # set cosy attribute to True
                G2.get_edge_data(node1, node2)[g.COSY] = True

    return G2


def add_all_hmbc_edges_to_graph(
    G2, hmbc: pd.DataFrame, h1_all: pd.DataFrame, c13_sorted: pd.DataFrame
):
    """
    Adds all HMBC edges to the molecular network graph using the provided HMBC, H1, and C13 data.

    This function updates the graph by adding edges corresponding to HMBC correlations between protons and carbons,
    utilizing the full set of H1 and sorted C13 dataframes.

    Args:
        G2 (nx.Graph): The molecular network graph to update.
        hmbc (pd.DataFrame): The HMBC DataFrame containing cross-peak information.
        h1_all (pd.DataFrame): The H1 DataFrame with all proton information.
        c13_sorted (pd.DataFrame): The sorted C13 DataFrame.

    Returns:
        nx.Graph: The updated graph with HMBC edges added.
    """

    G2 = add_hmbc_edges_to_graph(G2, hmbc, h1_all, c13_sorted)

    return G2


def add_hmbc_edges_to_graph(
    G2: nx.Graph, hmbc: pd.DataFrame, h1: pd.DataFrame, c13: pd.DataFrame
) -> nx.Graph:
    """
    Adds HMBC edges to the molecular network graph using the provided HMBC, H1, and C13 data.

    This function iterates through the HMBC DataFrame and adds edges to the graph between protons and carbons
    based on matching chemical shifts, marking each edge with an 'hmbc' attribute set to True.

    Args:
        G2 (nx.Graph): The molecular network graph to update.
        hmbc (pd.DataFrame): The HMBC DataFrame containing cross-peak information.
        h1 (pd.DataFrame): The H1 DataFrame with proton information.
        c13 (pd.DataFrame): The C13 DataFrame with carbon information.

    Returns:
        nx.Graph: The updated graph with HMBC edges added.
    """
    # add HMBC edges to G2
    logger.debug("Building HMBC edges")
    count = 0
    for i, row in hmbc.iterrows():
        # find the rows in h1 that have the same ppm vaslue as the f1_ppm value in the row
        df1 = h1[h1.ppm == row.f2_ppm]
        df2 = c13[c13.f1_ppm == row.f1_ppm]

        for j, row1 in df1.iterrows():
            for k, row2 in df2.iterrows():
                e1 = int(row1.atom_idx)
                e2 = int(row2.atom_idx)
                ppm1 = row1.f1_ppm
                ppm2 = row2.f1_ppm
                if (e1 == e2) or (ppm1 == ppm2):
                    continue
                if not G2.has_edge(e1, e2):
                    G2.add_edge(e1, e2, weight=1)
                    count += 1
                G2.get_edge_data(e1, e2)["hmbc"] = True

    return G2


def add_all_cosy_edges_to_graph(
    G2, cosy: pd.DataFrame, clipcosy: pd.DataFrame, h1_all: pd.DataFrame
):
    """
    Adds all COSY and CLIP-COSY edges to the molecular network graph using the provided data.

    This function generates and filters COSY and CLIP-COSY cross-peak combinations, then adds the corresponding
    edges to the graph, marking each with the appropriate attributes.

    Args:
        G2 (nx.Graph): The molecular network graph to update.
        cosy (pd.DataFrame): The COSY DataFrame containing cross-peak information.
        clipcosy (pd.DataFrame): The CLIP-COSY DataFrame containing cross-peak information.
        h1_all (pd.DataFrame): The H1 DataFrame with all proton information.

    Returns:
        nx.Graph: The updated graph with COSY and CLIP-COSY edges added.
    """

    cosy_combinations = create_cosy_combinations(cosy, h1_all)

    clipcosy_combinations = create_clipcosy_combinations(clipcosy, h1_all)

    kept_cosy_combinations = remove_duplicate_cosy_combinations(cosy_combinations)
    kept_clipcosy_combinations = remove_duplicate_cosy_combinations(
        clipcosy_combinations
    )

    G2 = add_cosy_edges_to_graph(G2, kept_cosy_combinations)
    G2 = add_cosy_edges_to_graph(G2, kept_clipcosy_combinations)

    return G2
