"""Constants and labels for the DA -> SPN -> cortex cartoon."""

import re

from da_labels import CLASS_LABEL

DA_ORDER = ["Sox6", "Aldh1a1+", "Anxa1", "Calb1", "Vglut2"]
N_SUBREGION = 3
ALL_FAMILIES = list(CLASS_LABEL)

DA_COLORS = {"Sox6": "#1f6f8b", "Aldh1a1+": "#d97706", "Anxa1": "#b91c1c",
             "Calb1": "#2f855a", "Vglut2": "#7c3aed"}
SUBTYPE_COLORS = {"D1_Sema5aNeg": "#2b8cbe", "D1_Sema5aPos": "#41ab5d", "D2_Sema5aNeg": "#de2d26"}
MACRO_COLORS = {
    "Limb/trunk motor": "#386cb0", "Oral/facial motor": "#71a5d4",
    "Other paper-defined MOs specializations": "#507b9c",
    "Somatosensory cortex": "#e8943a", "Gustatory and visceral cortex": "#c0392b",
    "Auditory cortex": "#8e44ad", "Visual cortex": "#8c6d31",
    "Posterior association cortex": "#0ca678", "Medial and orbital frontal cortex": "#984ea3",
    "Agranular insular cortex": "#3b5bdb", "Temporal–rhinal cortex": "#a65628",
    "Allocortical sources": "#566573", "Amygdalar sources": "#4daf4a",
}
FAMILY_ABBR = {
    "Limb/trunk motor": "Limb/trunk", "Oral/facial motor": "Oral/facial",
    "Other paper-defined MOs specializations": "Other MOs",
    "Somatosensory cortex": "Somatosensory", "Gustatory and visceral cortex": "Gust./visceral",
    "Auditory cortex": "Auditory", "Visual cortex": "Visual",
    "Posterior association cortex": "Post. assoc.", "Medial and orbital frontal cortex": "Med./orb. frontal",
    "Agranular insular cortex": "Agr. insular", "Temporal–rhinal cortex": "Temporal–rhinal",
    "Allocortical sources": "Allocortical", "Amygdalar sources": "Amygdalar",
}
ASPECT = 13.5 / 8.4
W_FAM, FAM_GAP, X_FAM0, X_BAND_R = 0.150, 0.015, 0.385, 0.875
MAX_PER_SUBROW = 3
SUBROW_H = 0.170
SPN_LABEL_FS = 6.2
FAM_TOP_ANCHOR = 0.950
ALLEN_LOCATION_MARK = {"0267": "#", "0268": "*"}


def short_msn(name):
    """Allen ABC-atlas cluster label, matching Extended Data Fig."""
    m = re.search(r"(?:(\d{4})_)?STR_(D[12])_(Sema5a(?:Neg|Pos))_Gaba_(\d+)", str(name))
    if not m:
        return str(name)
    cid, d, sema, n = m.groups()
    n += ALLEN_LOCATION_MARK.get(cid or "", "")
    return f"{d} Sema5a Gaba {n}" if sema == "Sema5aPos" else f"{d} Gaba {n}"
