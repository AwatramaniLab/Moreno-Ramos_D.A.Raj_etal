"""DA subtype order, labels and colors; cortical class labels."""

SUBTYPES = [
    ("Sox6.eYFP",             "Sox6+",            "#1f6f8b"),
    ("Aldh1a1.eYFP",          "Aldh1a1+",         "#d97706"),
    ("Anxa1.eYFP",            "Anxa1+",           "#b91c1c"),
    ("Sox6-AldhFlpo.mCherry", "Sox6+ Aldh1a1-",   "#db2777"),
    ("Calb1.eYFP",            "Calb1+",           "#2f855a"),
    ("Vglut2.eYFP",           "Vglut2+",          "#7c3aed"),
]

CLASS_LABEL = {
    "Limb/trunk motor":                        "Limb/trunk\nmotor",
    "Oral/facial motor":                       "Oral/facial\nmotor",
    "Other paper-defined MOs specializations": "Other MOs\nspecializations",
    "Somatosensory cortex":                    "Somatosensory",
    "Gustatory and visceral cortex":           "Gustatory/\nvisceral",
    "Visual cortex":                           "Visual",
    "Auditory cortex":                         "Auditory",
    "Posterior association cortex":            "Posterior\nassociation",
    "Temporal–rhinal cortex":             "Temporal–\nrhinal",
    "Agranular insular cortex":                "Agranular\ninsular",
    "Medial and orbital frontal cortex":       "Medial/orbital\nfrontal",
    "Amygdalar sources":                       "Amygdalar",
    "Allocortical sources":                    "Allocortical",
}
