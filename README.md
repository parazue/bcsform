# BCSForm

Open-access formulation development support for any drug substance.

Enter a drug by name, CAS number, SMILES or InChIKey. BCSForm fetches what is
publicly known about it, predicts what is not, classifies it, and works
through to a formulation route — showing its workings and naming the weakest
number it relied on at every step.

Built with Streamlit. No paid data sources, no API key required to run.

---

## Deploy

1. Create a new GitHub repository and push this directory to it.
2. Go to [share.streamlit.io](https://share.streamlit.io), sign in with
   GitHub, and choose **New app**.
3. Pick the repository, branch `main`, and main file `app.py`. Deploy.

The first build takes a few minutes, mostly RDKit. Nothing else to configure:
every data source used by default is free and keyless.

Python 3.12 is pinned in `.python-version`. On Streamlit Community Cloud,
set it under **Advanced settings** when you create the app.

### Run locally

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

### Run the tests

```bash
pip install -r requirements-dev.txt
pytest tests/ -q
```

418 tests, no network access required — the API layer is exercised against
recorded response shapes.

---

## What it does

| Page | What it gives you |
| --- | --- |
| **Classify** | BCS, DCS and developability filters, every property labelled measured, curated or predicted, with the weakest input named |
| **Formulate** | Ranked strategies with mechanism, risk and precedent — and the rejected ones with reasons |
| **Excipients** | Polymer screening by Hansen distance and Gordon-Taylor blend Tg, solvent screening with ICH class, compatibility flags by functional group |
| **Evidence** | Papers retrieved from Europe PMC, checked against Crossref for retraction |
| **Calculators** | Dose Number, MAD, f1/f2, release kinetics ranked by AIC, powder flow, Ostwald-Freundlich |
| **Troubleshoot** | Symptom to cause to confirmatory test, ten common failure modes |

Every recommendation carries its own retrieved, retraction-checked
references, and the whole set exports as Vancouver, APA, BibTeX or RIS.

## How it decides

**Classification.** Dose Number follows Amidon: `D0 = (dose / 250 mL) / lowest
solubility`. A compound is highly soluble at `D0 <= 1`. The DCS split for
Class II compares the dose to what dissolves in 500 mL, separating
dissolution-rate limited (IIa) from solubility limited (IIb) — the two need
opposite approaches.

**Permeability is the honest weak point.** No open model predicts Caco-2 Papp
reliably enough to assign a class with confidence. BCSForm uses Egan's
absorption model and returns three states including an explicit `uncertain`.
Where the call is borderline it reports *both* candidate classes rather than
committing to one. Supplying a measured Papp collapses it to a single answer.

**Strategy rules live in `rules/strategies.yaml`**, not in code, so a
formulation scientist can read and amend them without touching Python and a
reviewer can audit them. Unknown condition keys are rejected, not ignored.

## What it does not do

- It reasons about **molecules**; formulation happens with **solids**.
  Polymorph, hydrate state and crystallinity change the answer and cannot be
  inferred from a structure.
- Predicted solubility carries about **one log unit** of error — enough to
  move a borderline compound between Class I and Class II. The app says so
  when the Dose Number lands near the boundary.
- Polymer and solvent parameters are **literature-typical values for the named
  grade**, not measurements on your lot.
- It supports a decision; it does not make one. Every output needs
  experimental confirmation.

## Validation

Checked against five drugs with published BCS classes:

| Drug | Published | BCSForm |
| --- | --- | --- |
| Aspirin | I | I |
| Carbamazepine | II | II |
| Itraconazole | II | II, or IV if permeability is low |
| Metformin | III | III |
| Furosemide | IV | II, or IV if permeability is low |

The two hedged answers are descriptor-level limits, not bugs: both compounds
sit near Egan's boundary and the tool is required to say so. A measured Papp
resolves each to the published class.

---

## References

Each recommended strategy has a **Find papers for this approach** button.
It runs a two-tier Europe PMC search — drug plus carrier plus technique
first, then the carrier and technique alone so a molecule with no
literature of its own still gets evidence for the method — checks every
DOI against Crossref for retraction, and lists what survives.

Each entry links to the DOI, to PubMed, and to free full text where it
exists. Nothing is composed from memory: a paper with no resolvable DOI or
PMID is not shown at all.

The references gathered across a session merge into one deduplicated,
numbered bibliography at the foot of the Formulate page, exportable as:

| Format | Use |
| --- | --- |
| Vancouver | Numbered, the convention in pharmaceutical journals |
| APA | Author-date |
| BibTeX | LaTeX, Overleaf |
| RIS | EndNote, Mendeley, Zotero |

Add a strategy to `rules/strategies.yaml` and give it an entry in
`STRATEGY_TERMS` in `core/references.py`; a test fails if a strategy has no
search terms, so the two cannot drift apart.

---

## Login

Authentication is **optional and off by default** — the app is open access,
which is the point of it. Adding an `[auth]` block to secrets turns sign-in
on for every page; adding `[access]` restricts it further.

**No passwords are stored.** Identity is delegated to an OpenID Connect
provider — Google, Microsoft Entra, Auth0, Okta or institutional single
sign-on — so there is no password database to leak, no reset flow to abuse
and no credential handling in this codebase. A shared-password gate would
be simpler and materially weaker; it is deliberately not offered.

### Turning it on

1. Register an OAuth client with your provider. Set the redirect URI to
   `https://YOUR-APP.streamlit.app/oauth2callback`, and add
   `http://localhost:8501/oauth2callback` as well for local work.
2. Copy `.streamlit/secrets.toml.example` to `.streamlit/secrets.toml` and
   fill in `client_id`, `client_secret`, `redirect_uri`,
   `server_metadata_url`, and a `cookie_secret` generated with
   `python -c "import secrets; print(secrets.token_hex(32))"`.
3. On Streamlit Community Cloud, paste the same content into
   **Settings → Secrets** rather than committing it. `secrets.toml` is in
   `.gitignore`.

### Restricting who may sign in

```toml
[access]
allowed_domains = ["youruniversity.edu"]
allowed_emails  = ["collaborator@elsewhere.org"]
```

With neither key set, anyone with an account at your provider is let in.
Domains are matched **exactly**, never as a suffix, so `lab.edu.attacker.net`
cannot pass an allowlist of `lab.edu`. An address the provider reports as
unverified is refused, because an unverified address can be claimed by
someone who does not own it. Both cases have tests.

Configuring authentication also makes Streamlit enable CORS and XSRF
protection itself, overriding `config.toml`.

---

## Security

The threat model is a public, unauthenticated web app that takes user text
and makes outbound HTTP calls.

| Control | Where |
| --- | --- |
| Strict input validation — allow-list patterns, reject rather than escape | `core/security.py` |
| Outbound host allowlist, exact match, HTTPS and port 443 only | `core/security.py` |
| DNS-rebinding guard: private, loopback, link-local and reserved addresses refused | `core/security.py` |
| Redirects followed only while they stay on the allowlist | `core/security.py` |
| Response size cap before parsing, per-host rate limiting, request timeouts | `core/security.py` |
| Parameterised SQL throughout; cache keys are SHA-256 digests, never user text | `core/cache.py` |
| `yaml.safe_load` everywhere; rule-base condition keys checked against a known set | `core/strategy.py` |
| No `eval`, `exec`, `pickle`, `subprocess` or `shell=True` anywhere | whole codebase |
| No `unsafe_allow_html`, so Streamlit's escaping is never bypassed | all pages |
| Stack traces hidden from users (`showErrorDetails = false`) | `.streamlit/config.toml` |
| Identity delegated to an OIDC provider; no password storage anywhere | `core/auth.py` |
| Access allowlist matches domains exactly, refuses unverified emails | `core/auth.py` |
| Dependencies pinned to the tested versions | `requirements.txt` |
| CI runs `bandit` and weekly `pip-audit` | `.github/workflows/tests.yml` |

`tests/test_security.py`, `tests/test_fuzz.py` and `tests/test_auth.py` cover SSRF, injection,
control-character smuggling, oversized input, domain-suffix attacks on the
access list, and several hundred adversarial numeric and SMILES inputs. Bandit reports no issues.

**Known advisory.** `pillow` 13.0.0 carries CVE-2026-137940 with no fixed
version published at the time of writing. It arrives transitively through
Streamlit; BCSForm itself processes no user-supplied images, so the affected
paths are not reached. The weekly `pip-audit` run will surface a fix when one
ships.

If you add a data source, add its host to `ALLOWED_HOSTS` — a request to any
other host is refused before it is made.

---

## A note on PubChem's SMILES properties

PubChem renamed its SMILES properties in July 2025: `CanonicalSMILES`
became `ConnectivitySMILES` and `IsomericSMILES` became `AbsoluteSMILES`.
Code written against the old names receives no structure, which silently
disables RDKit, the predicted-solubility fallback and every excipient
calculation — the classification simply reads `unknown`, as though the
molecule were at fault.

`core/fetchers/pubchem.py` requests the current names, falls back to the
legacy ones, accepts whichever key comes back, and finally tries the
dedicated `/property/SMILES/TXT` endpoint. The Classify page carries a
**Diagnostics** panel that names the first broken link rather than leaving
you to guess.

## Data sources

All free. None requires a key for the default feature set.

| Source | Used for | Licence |
| --- | --- | --- |
| [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) | Descriptors, experimental melting point, solubility, pKa | Public domain |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) | ALogP, cx pKa, max phase | CC-BY-SA 3.0 |
| [openFDA](https://open.fda.gov) | Approved dosage forms, label excipients | Public domain |
| [Europe PMC](https://europepmc.org/RestfulWebService) | Literature retrieval | Metadata open |
| [Crossref](https://api.crossref.org) | DOI resolution and retraction flags | Open |
| [RDKit](https://www.rdkit.org) | Descriptors, substructure matching | BSD-3 |

ChEMBL is CC-BY-SA, so it is queried live and cached per session only —
nothing share-alike is written into a shipped data file. This keeps the code
MIT and the curated tables CC-BY-4.0.

## Roadmap

Phase 2: GI absorption simulation, QbD and DoE module, PDF report export,
EPA CompTox and PatentsView integration, per-user saved analyses now that
sign-in exists.

## Licence

Code MIT. Curated data files in `data/` CC-BY-4.0. See `LICENSE`.
