# Environment records

| Route | Specification | Status |
|---|---|---|
| Statistics, figures and author-side staging | `analysis.yaml` | Versions inspected locally; fresh solve untested |
| AlphaGenome inference | `inference.yaml` | Record/template; CUDA resolution untested; GPU parity checked in the existing research environment ([review](../../docs/reviews/gpu_parity_20261202.md)) |
| PyTorch Cerberus inference | `cerberus.md` | Record of the validated Apptainer image and venv (torch 2.11.0+cu128); fresh build untested |
| AlphaGenome 2 API calls and conditioning preparation | `alphagenome2.yaml` | Direct packages of the research AG2 environment (alphagenome 2.0.0); fresh solve untested |
| Borzoi sequence-edit profiles | `requirements-borzoi.txt` | Direct requirements extracted from the archived Borzoi freeze; fresh environment untested |
| Enformer sequence-edit profiles | `requirements-enformer.txt` | Direct requirements extracted from the archived Enformer freeze; fresh environment untested |

Use separate Borzoi and Enformer environments. Their archived NumPy and pandas
versions differ from each other and from the CPU analysis environment. Select
their interpreters with `sequence_edit_inference.borzoi.python` and
`sequence_edit_inference.enformer.python` in `config/local.yaml`. Preparation
and profile reduction use the CPU analysis interpreter. Model-profile scoring
uses the selected model interpreter.

The complete historical pip freezes are release files under
`sequence_edits_predictions_v1/environments/`. The requirements files retain
the observed direct package versions and identify their source hashes. They
also declare PyYAML, required by the migrated configuration helper but absent
from those historical freezes. They do not pin transitive dependencies or
reconstruct an original Python/CUDA installation. Python versions, compatible
GPU driver builds and fresh dependency resolution remain unverified. The
recorded CUDA package set is in each complete freeze. No environment was
installed during migration.

The staged `sequence_edits_predictions_v1/inference_runs.json` records Borzoi
source revision `f10f8c799639dd2cfc0c1eb09499bfc47ab9cf8a` and TensorFlow
Baskerville revision `b06950be1be704ab09ab23ffb6f5102d9e2a63a0`. Borzoi requires
that TensorFlow `baskerville.seqnn` implementation on its interpreter's import
path. Cerberus instead uses PyTorch Baskerville revision
`7d4973ea33d9ecd39a4c3c7b8afd747bd5e6dd61`. Both implementations use the module
name `baskerville`; keep their source paths in their respective model
environments. Enformer loads the supplied SavedModel directly through
`tf.saved_model.load`; this migrated route does not download a Hub model.
Checkpoint paths and Borzoi/Cerberus parameter JSON paths remain local settings.
Recorded source revisions identify the archived inputs; GPU equivalence of
the migrated Borzoi and Enformer drivers remains untested.

Author-side staging uses the CPU environment's NumPy, pandas, PyArrow and
PyYAML plus Python's standard library. The sequence-edit XLSX reader uses
`zipfile` and XML parsing; it does not require openpyxl. Public reproduction
starts with staged artifacts and does not require the source workspaces,
model environments or XLSX inputs.

The AlphaGenome 2 rules that import the client (`alphagenome2_{permutation,gradient,conditioning}.py`
for CRISPRi cohorts, `sequence_edits/ag2_profiles.py` for sequence edits) run
`software.alphagenome2_python`, an interpreter of `alphagenome2.yaml`. The research environment additionally held matplotlib,
seaborn and Qt packages, which the scorer does not import. The client needs
outbound HTTPS to `gdmscience.googleapis.com:443` and the user's own API keys
(`docs/scoring_new_data.md`).
