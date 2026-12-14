"""Frozen BoundCell algorithms, vendored verbatim from the analysis repository.

Only import paths were changed (see ``PROVENANCE`` and ``docs/provenance.md``).
Do not edit these modules: every published number depends on them bit for bit.
"""

#: SHA256 of each original source file at the time it was vendored.
PROVENANCE = {
    "strict_boundary.py": ("boundcell/_strict_boundary.py",
                           "8411dde5fbd8a5c2854a05e2a01330bc40806fc0b9b392f61bc1ee56e245383d"),
    "bounds.py": ("boundcell/bounds.py",
                  "63110f6eaa3fd80ca851a751942445221bf665120a7cee0b837e4463a8347f84"),
    "confidence.py": ("boundcell/confidence.py",
                      "7ba27d401275762144d2c28198e08a1056845372298641d4be5e5d9d8ab55ee9"),
    "paired_v1.py": ("scripts/paired_donor_inference_v1/inference.py",
                     "72dd8cc5703d329a2d588eed3fcfe60d20932701b6ac018455804d1bd6cdd3e1"),
    "paired_v2.py": ("scripts/paired_donor_inference_v2/inference.py",
                     "84603d84d34ba2203ffbfb0343f2ef45d8d156ad3b54d29779649638d8f2e4b0"),
    "paired_v3.py": ("scripts/paired_donor_inference_v3/inference.py",
                     "342ed328f05752d42c2a3df77f357becfefc9dea7a77fcfd2b0a656694adb1f5"),
}
