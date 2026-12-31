# Spatial Stochastic Model of a Solid Tumor Under Treatment
 
**Author:** Saptak Bhoumik  
**Email:** saptakbhoumik.acad@gmail.com

---

## Note on Originality

Each individual method used here is not new and not unique. The specific combination of these methods is my own work. And I hope it does bring something useful to the table.  

## Disclaimer on Parameter Count

This model has a very large number of parameters. I know this. I accept this risk on purpose. My reason is simple: this model is meant to be fitted for ONE patient, using lab experiments on that patient's own cells, and I expect that future technology will be able to run many of these experiments in parallel. If I limit the model too much right now, it would add little beyond existing work. Later, parameter sharing and sparsity rules can reduce the parameter count, and a sensitivity analysis will show which parameters matter most.

---

## Table of Contents

- [Overview](#overview)
  - [What Problem This Solves and Main Goals](#what-problem-this-solves-and-main-goals)
  - [Which Cancers This Model Covers](#which-cancers-this-model-covers)
  - [How the Whole Model Fits Together](#how-the-whole-model-fits-together)
- [Biology Primer](#biology-primer)
- [Step-by-Step Breakdown (No Maths)](#step-by-step-breakdown-no-maths)
- [Detailed Model Equations](#detailed-model-equations)
  - [Step 1: Tumor Shape Assumptions and Finding the Tumor Center](#step-1-tumor-shape-assumptions-and-finding-the-tumor-center)
  - [Step 2: Biopsy Sampling and Spatial Recording](#step-2-biopsy-sampling-and-spatial-recording)
  - [Step 3: Estimating Initial Cell Counts](#step-3-estimating-initial-cell-counts)
  - [Step 4: Fixed 3D Grid and Time-0 Initialization](#step-4-fixed-3d-grid-and-time-0-initialization)
  - [Step 5: Cell States](#step-5-cell-states)
  - [Step 6: Cell Fate as a Three-Stage Markov Chain](#step-6-cell-fate-as-a-three-stage-markov-chain)
  - [Step 7: Hazard Rates and Single-Step Transition Probabilities](#step-7-hazard-rates-and-single-step-transition-probabilities)
  - [Step 8: Fast Cell Counting with Multinomial Draws](#step-8-fast-cell-counting-with-multinomial-draws)
  - [Step 9: Drug and Substance Transport (PK)](#step-9-drug-and-substance-transport-pk)
  - [Step 10: Direct Intratumoral Injection](#step-10-direct-intratumoral-injection)
  - [Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance](#step-11-tissue-volume-bookkeeping-cell-swelling-and-debris-clearance)
  - [Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration](#step-12-mechanical-crowding-solid-pressure-and-cell-migration)
  - [Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter](#step-13-interstitial-fluid-pressure-fluid-exchange-and-flux-limiter)
  - [Step 14: Adaptive 3D Grid (Octree Split and Merge)](#step-14-adaptive-3d-grid-octree-split-and-merge)
  - [Step 15: Systemic Organ Toxicity and Clearance Feedback](#step-15-systemic-organ-toxicity-and-clearance-feedback)
  - [Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs](#step-16-cytokine-release-syndrome-crs-and-rescue-drugs)
  - [Step 17: Active Drug Metabolites and Cellular Byproducts](#step-17-active-drug-metabolites-and-cellular-byproducts)
  - [Step 18: Endogenous Adaptive Immune System (T Cells)](#step-18-endogenous-adaptive-immune-system-t-cells)
  - [Step 19: Engineered CAR-T Cells](#step-19-engineered-car-t-cells)
  - [Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)](#step-20-physical-interventions-surgery-ablation-and-radiotherapy)
  - [Step 21: Order of Calculations Inside One Time Step](#step-21-order-of-calculations-inside-one-time-step)
- [Equation-by-Equation Intuition](#equation-by-equation-intuition)
  - [Intuition for Step 7: Hazard Rates and Single-Step Transition Probabilities](#intuition-for-step-7-hazard-rates-and-single-step-transition-probabilities)
  - [Intuition for Step 8: Fast Cell Counting with Multinomial Draws](#intuition-for-step-8-fast-cell-counting-with-multinomial-draws)
  - [Intuition for Step 9: Drug and Substance Transport (PK)](#intuition-for-step-9-drug-and-substance-transport-pk)
  - [Intuition for Step 10: Direct Intratumoral Injection](#intuition-for-step-10-direct-intratumoral-injection)
  - [Intuition for Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance](#intuition-for-step-11-tissue-volume-bookkeeping-cell-swelling-and-debris-clearance)
  - [Intuition for Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration](#intuition-for-step-12-mechanical-crowding-solid-pressure-and-cell-migration)
  - [Intuition for Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter](#intuition-for-step-13-interstitial-fluid-pressure-fluid-exchange-and-flux-limiter)
  - [Intuition for Step 14: Adaptive 3D Grid (Octree Split and Merge)](#intuition-for-step-14-adaptive-3d-grid-octree-split-and-merge)
  - [Intuition for Step 15: Systemic Organ Toxicity and Clearance Feedback](#intuition-for-step-15-systemic-organ-toxicity-and-clearance-feedback)
  - [Intuition for Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs](#intuition-for-step-16-cytokine-release-syndrome-crs-and-rescue-drugs)
  - [Intuition for Step 17: Active Drug Metabolites and Cellular Byproducts](#intuition-for-step-17-active-drug-metabolites-and-cellular-byproducts)
  - [Intuition for Step 18: Endogenous Adaptive Immune System (T Cells)](#intuition-for-step-18-endogenous-adaptive-immune-system-t-cells)
  - [Intuition for Step 19: Engineered CAR-T Cells](#intuition-for-step-19-engineered-car-t-cells)
  - [Intuition for Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)](#intuition-for-step-20-physical-interventions-surgery-ablation-and-radiotherapy)
- [Parameter Overview](#parameter-overview)
- [What Is Not Finished Yet (Planned Work)](#what-is-not-finished-yet-planned-work)
- [Known Limits and Simplifications](#known-limits-and-simplifications)
- [Master Symbol Table](#master-symbol-table)
- [Short Glossary of Biology Words](#short-glossary-of-biology-words)

---

## Overview

### What Problem This Solves and Main Goals

A solid tumor is not a uniform bag of identical cells. Different parts of the same tumor receive different amounts of blood, oxygen, and drug. Different regions also contain different mutated cell groups (clones), some of which resist chemotherapy or hide from the immune system. At the same time, strong doses of drugs harm healthy organs like bone marrow, heart, liver, and kidneys.

Most simple tumor models treat the whole tumor as one well-mixed number, so they miss local pockets where resistant cells hide. On the other hand, models that simulate every single cell as a separate computer object become too slow for real human tumors, which hold billions of cells.

This project builds a hybrid spatial stochastic model for one patient. Instead of tracking individual cells in 3D space, we divide the tumor and a surrounding margin of healthy tissue into fixed 3D boxes (voxels). Inside each box, we track exact cell counts across states using fast probability draws, while coupling all boxes to blood flow, drug diffusion, physical tissue pressure, organ toxicity, and immune attack.

The four main goals of this simulation framework are:

1. **Reduce drug dose and side effects:** Find lower drug amounts that still control or shrink the tumor while keeping healthy organs safe.
2. **Optimize treatment schedules:** Choose when to give drugs, injections, immunotherapy, radiotherapy, or surgery to maximize tumor control and minimize harm to healthy tissue.
3. **Understand tumor dynamics:** Study how spatial drug penetration, tissue pressure, cell damage, mutations, and immune responses interact over time.
4. **Predict and compare treatments for one patient:** Test different treatment mixes and sequences for a specific patient's tumor profile before choosing a strategy.

*(Note: A fifth long-term goal is to update the model dynamically as new scans and blood tests arrive during treatment. That online update layer is listed in the planned work section.)*

### Which Cancers This Model Covers

- **Works for:** Localized, well-defined solid tumor masses that have a clear 3D boundary on MRI or CT scans and can be sampled with biopsies. This includes most carcinomas (cancers of organ linings such as breast, lung, liver, kidney, colorectal, pancreatic, and prostate masses) as well as other well-defined solid masses such as localized soft-tissue sarcomas and localized melanoma tumors.
- **Does NOT cover (without extra modules):** Blood cancers (leukemia, lymphoma, multiple myeloma), widely spread multi-site metastatic disease, diffuse cancers with no clear boundary on scans, or primary brain tumors (which would need a separate blood-brain barrier transport model in the drug transport layer).

### How the Whole Model Fits Together

```text
+-----------------------------------------------------------------------+
|  INITIALIZATION AT TIME t = 0 (Steps 1 to 4)                          |
|  MRI/CT scans + Radial/Chord biopsies -> Imaging-Guided Co-kriging    |
|  -> Initial 3D fixed grid of cell counts, clones, and tissue volumes  |
+-----------------------------------+-----------------------------------+
                                    |
                                    v
+=======================================================================+
|                MAIN SIMULATION LOOP (Step t -> t + dt)                |
|                                                                       |
|  1. SYSTEMIC BODY & TRANSPORT LAYER (Steps 9, 10, 15, 16, 17, 18, 19) |
|     - Drug/metabolite flow between blood, peripheral body, and boxes  |
|     - Oxygen, nutrients, MMP enzymes, metabolic acid, lysis signals   |
|     - Systemic toxicity (bone marrow Friberg, organs, CRS + rescue)   |
|     - Immune pools (macrophages, endogenous T cells, CAR-T cells)     |
|                                   |                                   |
|                                   v                                   |
|  2. LOCAL CELL FATE LAYER (Steps 5, 6, 7, 8)                          |
|     - Local concentrations + crowding + immune ratio -> Hazard rates  |
|     - 3-stage Markov probabilities -> Fast Multinomial count draws    |
|     - Updates live cell states, births, deaths, and death modes       |
|                                   |                                   |
|                                   v                                   |
|  3. TISSUE VOLUME, MECHANICS & SPATIAL LAYER (Steps 11, 12, 13, 14)   |
|     - Cell swelling, mitosis/death water shifts, ECM, debris cleanup  |
|     - Solid pressure pushes cells; fluid pressure drives Darcy flow   |
|     - Active cell crawling + pressure pushing between neighbor boxes  |
|     - Adaptive octree grid: split steep fronts, merge flat regions    |
|                                   |                                   |
|                                   v                                   |
|  4. DISCRETE PHYSICAL INTERVENTIONS AT SCHEDULED TIMES (Step 20)      |
|     - Surgery (excision), local ablation, or fractionated radiation   |
+=======================================================================+
``` 

---

## Biology Primer

This section explains the main biology ideas in simple words for readers without a biology background. It is not a complete biology textbook, but it should help you understand the model. I do not have a biology background so even for me it is useful

- **Tumor and carcinoma:** A tumor is an abnormal lump of cells that grows when normal growth controls break. A carcinoma is a solid tumor that starts in the lining of an organ (like breast, lung, or colon).
- **Biopsy:** A small physical sample of tissue removed from the tumor with a needle so a lab can inspect the cells and DNA under a microscope or sequencer.
- **Perfusion and hypoxia:** Perfusion means blood flow through tissue. Think of blood vessels as water pipes feeding a field. Well-perfused areas sit near working pipes and get plenty of oxygen and drugs. Poorly perfused areas sit far from working pipes, have very little oxygen (called **hypoxia**), and receive much less drug.
- **Extracellular matrix (ECM) and MMP:** Cells do not float in empty air. They sit inside a wet protein scaffold (like collagen fibers) called the **extracellular matrix (ECM)**. Think of ECM as a sponge-like web holding bricks together. Some cells secrete enzymes called **MMPs** (matrix metalloproteinases) that chew through this web so tumor cells can push or crawl outward.
- **Interstitial fluid and lymphatics:** The water filling the tiny spaces between cells and ECM fibers is **interstitial fluid**. Excess fluid normally drains out through tiny waste pipes called **lymphatic vessels**. Inside a tumor core, those drain pipes are often crushed, causing high fluid pressure.
- **Cell cycle:** A dividing cell goes through ordered stages, like a factory assembly line:
  - `G0` (quiescent): resting, parked outside the active cycle.
  - `G1`: growing and checking if conditions are safe to divide.
  - `S`: copying its DNA.
  - `G2M`: final checks and splitting into two daughter cells (mitosis).
  - Many drugs only attack cells in specific stages (for example, `S` or `G2M`), so resting `G0` cells often survive.
- **Maturity and stem-like cells:** Cells in tissue sit on a ladder from immature stem-like cells (which can self-renew many times and often resist drugs) to mature differentiated cells (specialized workers that rarely divide). Cancer cells can sometimes slide backward down this ladder under stress (plasticity).
- **Clone and mutation:** A mutation is a permanent change in a cell's DNA. A group of cancer cells that share the same set of mutations is called a **clone**. One clone may resist Drug A while another clone resists immune attack.
- **Senescence and SASP:** A damaged cell can permanently lock its brakes so it never divides again, without dying right away. This permanent retirement is **senescence**. Even though senescent cells stop dividing, they release chemical warning signals called **SASP** that can irritate nearby tissue or change how neighbor cells react to drugs.
- **Apoptosis vs. necrosis:** Cells die in different ways. **Apoptosis** is neat, planned self-destruction where the cell shrinks and packages its remains cleanly (quiet death). **Necrosis** is messy death where the cell swells and bursts open, dumping toxic inner contents and alarm signals (**DAMPs**) into the space around it. A dead center of a tumor is called a **necrotic core**.
- **Pharmacokinetics (PK) and Pharmacodynamics (PD):** PK describes what the body does to a drug (how it moves through blood, enters tissue, turns into byproducts called **metabolites**, and gets cleared by liver or kidneys). PD describes what the drug does to cells (how local drug concentration changes cell death, damage, or division rates).
- **Hazard rate:** The instantaneous rate at which an event (like cell death or division) happens per unit time, given the cell has not changed yet. Think of it as the ticking speed of a random alarm clock.
- **Immune system (macrophages, T cells, checkpoints, CAR-T, CRS):**
  - **Macrophages** are cleanup cells (like garbage trucks) that eat dead cell debris and show pieces of dead tumor cells (**antigens**) to alert the rest of the immune system.
  - **T cells** are adaptive hunter cells that learn to recognize tumor antigens and kill matching cancer cells. Under heavy stress, hypoxia, or tumor "stop" signals (called **checkpoints** like PD-L1), T cells get tired and stop fighting (**exhaustion**). **Checkpoint inhibitor** drugs (anti-PD-1, anti-CTLA-4) block these stop signals so T cells keep fighting.
  - **CAR-T cells** are a patient's own T cells genetically engineered in a lab to recognize a specific target marker on cancer cells, then infused back into the blood or injected into the tumor.
  - **Cytokine Release Syndrome (CRS)** is a dangerous body-wide inflammatory storm that can happen when many CAR-T cells activate at once and trigger macrophages to flood the blood with inflammatory signals (like IL-6). Rescue drugs like **tocilizumab** (blocks IL-6 receptors) and **dexamethasone** (a steroid) calm this storm down.
- **Myelosuppression:** Chemotherapy harms fast-dividing stem cells in the bone marrow. Because mature white blood cells take days to grow from stem cells, blood counts drop to a low point 1 to 2 weeks after a chemo dose, which limits how much drug a doctor can safely give.

---

## Step-by-Step Breakdown (No Maths)

1. **Tumor shape and center:** We treat the tumor as one localized 3D solid mass with a clear boundary on imaging, surrounded by a buffer of healthy tissue. We locate the least-perfused (most oxygen-poor or dead) spot as the tumor center to serve as a geometric reference landmark for biopsy sampling.
2. **Biopsy sampling:** Because cell types are spread unevenly across the tumor, we take multiple biopsies along a chord (straight line across the mass) or radially (from center to outer rim). We record the exact 3D coordinates of every sample along with the live cancer and non-cancer cells found there.
3. **Counting cells:** Using MRI or CT scans, we subtract non-cellular structural regions to estimate the cellular volume of the mass, and combine this with cell counts per unit volume from the biopsy samples to estimate total cells and cancer cells. We plan to compare a simple whole-tumor scaling estimate against summing across spatial grid boxes.
4. **Fixed 3D grid and time-0 initialization:** We overlay a fixed 3D grid of cuboidal boxes (like 3D MRI pixels) covering both the tumor and a healthy tissue margin. For boxes that were not directly biopsied, we populate initial cell counts and clone mixes at time zero using Imaging-Guided Co-kriging, which combines biopsy locations with 3D imaging maps.
5. **Cell states:** Each live cancer cell is labeled by five traits: its DNA damage level, its physical (membrane/organelle) damage level, its cell-cycle phase (resting, growing, copying DNA, dividing, or permanently senescent), its genetic clone, and its maturity level. Resident healthy cells use the same structure without malignant mutations or backward dedifferentiation.
6. **Three-stage cell fate:** In each time step, a cell's fate is split cleanly into three stages using the chain rule of probability. Stage 1 picks what general event happens (nothing changes, damage changes, cycle phase changes, maturity changes, genetic mutation, division into two daughters, or death). Stage 2 picks the next phase, maturity, new clone, daughter clone pair, or death type. Stage 3 picks the resulting damage levels after mutation or division.
7. **Hazard rates and transition probabilities:** Each Stage 1 event has a continuous-time hazard rate driven by local drug, nutrient, and microenvironment concentrations through smooth saturating Hill curves, allowing baseline scaling, direct drug-induced pathways, and two-way drug synergy or antagonism. Integrating these hazards over a small time step gives Stage 1 probabilities, while normalized instantaneous weights averaged over the event time give Stage 2 and Stage 3 probabilities.
8. **Fast cell counting:** Instead of simulating billions of cells one by one, we group identical cells in each box and draw how many take each transition in one step using Multinomial probability distributions. From these counts we track exact births, deaths, state inflows, and state outflows, and we can use either random draws or exact expectations.
9. **Drug and substance transport (PK):** We track concentrations of drugs, oxygen, nutrients, and locally produced molecules across the whole body and every tumor box. Well-perfused tumor boxes equilibrate quickly with central blood, poorly perfused boxes exchange slowly by neighbor-to-neighbor diffusion and fluid drag, oxygen and nutrients stay fixed at normal blood levels in well-perfused regions, and tumor-made molecules are tracked locally everywhere with blood washout.
10. **Direct intratumoral injection:** When a drug or immunotherapy is injected directly into the tumor instead of into a vein, we inject mass as a local source spread over the needle track boxes. Those depot boxes temporarily run their own local transport equations even if they are well-perfused, while returning washout mass to blood so total drug is strictly conserved.
11. **Tissue volume, cell swelling, and debris clearance:** Every fixed box tracks the exact physical volume of five mutually exclusive parts: live cells, hydrated ECM scaffold, free interstitial fluid, uncleared dead cell debris, and other acellular space like vessel lumens. Cells can swell or shrink over time in response to drugs by exchanging water with the free fluid, dividing cells draw water from the fluid, dying cells split into residual debris plus released water, and macrophages clear dead debris.
12. **Crowding, solid pressure, and cell migration:** When the solid parts inside a box get crowded, mechanical contact inhibition slows down cell-cycle entry and division. When solid packing rises past a stress-free level, solid pressure builds up and physically pushes cells into lower-pressure neighbor boxes, working alongside active cell crawling guided by space, ECM thickness, and chemical gradients.
13. **Interstitial fluid pressure and exchange:** When total physical volume inside a box exceeds its fixed box size, fluid pressure rises and drives water out through capillaries, lymphatic vessels, and porous neighbor faces; when debris clears and volume drops, fluid flows back in. A symmetric outflow limiter guarantees fluid never goes below its physical minimum while conserving water across every shared face.
14. **Adaptive 3D grid (split and merge):** Because boxes stay fixed in space, we adjust resolution where needed. Where cell types, packing, or drug levels change sharply across neighbors (or where cancer invades a coarse healthy margin or a needle depot forms), we split one cube cleanly into 8 smaller sub-cubes using neighbor gradients. Where 8 sibling sub-cubes become uniform again, we merge them back into 1 cube while preserving exact cell counts, volumes, and drug mass.
15. **Systemic organ toxicity and clearance feedback:** Blood drug levels drive two kinds of healthy-organ harm. Fast-renewing tissues like bone marrow and gut lining follow a maturation pipeline (Friberg model) that captures delayed count drops and rebound. Slow or non-dividing organs like heart, liver, kidneys, nerves, lungs, and brain accumulate direct injury from chemo, immune side effects, and CAR-T off-tumor attack, and liver or kidney injury slows down drug clearance from the blood.
16. **Cytokine Release Syndrome and rescue drugs:** When CAR-T cells engage tumor targets and activate macrophages, they release systemic inflammatory cytokines into the blood. We track this storm, its suppression by steroids, and its receptor blockade by tocilizumab, feeding the remaining active storm level into bone marrow suppression and brain/organ injury constraints.
17. **Active drug metabolites and cellular byproducts:** Chemically inactive waste is ignored because elimination rates already handle it. Active or toxic drug metabolites are coupled directly to parent drug breakdown (in blood for liver-activated drugs, or locally in boxes for hypoxia-activated prodrugs). Living cells also produce metabolic acid (stronger under low oxygen), while dying necrotic cells and senescent cells release a lumped lysis and SASP signal.
18. **Endogenous adaptive immune system (T cells):** Dying immunogenic tumor cells release antigens that expand a systemic pool of tumor-reactive T cells in the blood (boosted by macrophages, vaccines, or checkpoint drugs, and suppressed by bone marrow loss or lymphotoxic chemo). T cells enter boxes from blood (blocked by dense ECM, attracted by lysis signals), get exhausted by tumor checkpoints, hypoxia, and acid, and kill tumor cells based on the local T-cell-to-cancer ratio and clone visibility.
19. **Engineered CAR-T cells:** CAR-T cells can be infused into blood or injected straight into the tumor. They share the blood expansion niche with natural T cells (so pre-CAR-T chemo boosts expansion), form long-lived memory cells, face ECM and fluid-pressure barriers when entering from blood, multiply locally when meeting target-bearing tumor cells, kill target clones, and trigger secondary natural T-cell priming as tumor cells break open.
20. **Physical interventions (surgery, ablation, radiotherapy):** Discrete physical treatments act as sudden operators at scheduled times. Surgery removes a chosen fraction of tissue in targeted boxes and handles the cavity or stitched margin. Local ablation (freezing or heating) kills cells in place, collapses local blood vessels, and releases necrotic debris and immune signals. Fractionated radiotherapy applies oxygen- and cycle-dependent DNA damage jumps and prompt lethal hits across repeated daily doses, letting healthy cells repair faster between fractions.
21. **Order of calculations inside one time step:** Every discrete step runs in a strict sequence to prevent circular math: first compute mechanical crowding, solid and fluid pressures, and capped fluid fluxes from current box volumes; second evolve the linear drug and substance transport ODEs, followed by the jointly coupled organ toxicity, immune, and CRS ODEs; third run local cell Markov transitions and update debris, ECM, cell swelling, and fluid volume; fourth move cells between boxes by crawling and pressure pushing and update box volumes; finally apply any scheduled physical interventions, octree split/merge updates, and healthy-margin buffer checks.


---

## Detailed Model Equations

### Step 1: Tumor Shape Assumptions and Finding the Tumor Center

**1. What this step does**

This step defines the 3D domain of the model and identifies a single geometric reference center inside the tumor for guiding initial biopsy sampling.

**2. The equations**

We model one localized, well-defined solid tumor mass surrounded by a buffer region of healthy tissue. Let `D_domain` be the 3D spatial region covered by the simulation, and let `D_tumor(0)` be the initial 3D tumor region segmented from MRI or CT imaging at time `t = 0`:

```text
D_domain = D_tumor(0) U D_margin(0)
```

where `D_margin(0)` is the surrounding healthy-tissue buffer layer.

The geometric reference center of the tumor `x_center` is defined as the point inside `D_tumor(0)` with the lowest measured blood perfusion (typically the most oxygen-poor or necrotic core):

```text
x_center = argmin over x in D_tumor(0) of Perfusion_scan(x)
```

**3. Intuition**

A solid tumor usually has better blood supply near its outer edge and poor blood supply near its interior. Finding the spot with the lowest blood flow on a scan gives us a clear landmark (`x_center`), confirmed by pathology when biopsies show the lowest viable cell count and highest dead tissue there. Note that blood flow and extracellular scaffolding are NOT assumed to be uniform across the tumor in the final model; `x_center` is used purely as a spatial anchor for biopsy planning in Step 2.

**4. Symbol list for Step 1**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `D_domain` | Full 3D simulated spatial domain (tumor plus healthy margin) | 3D region in `R^3` |
| `D_tumor(0)` | Initial 3D tumor mass region segmented from imaging at `t = 0` | 3D region in `R^3` |
| `D_margin(0)` | Initial surrounding healthy-tissue buffer region at `t = 0` | 3D region in `R^3` |
| `x` | 3D position vector `(x1, x2, x3)` inside the domain | length (e.g., mm) |
| `Perfusion_scan(x)` | Blood perfusion intensity at position `x` from MRI or CT scan | >= 0 |
| `x_center` | Reference center of the tumor (lowest perfusion point) | 3D point in `D_tumor(0)` |

---

### Step 2: Biopsy Sampling and Spatial Recording

**1. What this step does**

This step defines how physical tissue samples are taken from the tumor at time `t = 0` and what spatial and cellular data are recorded from each sample.

**2. The equations**

Because cell types are not spread evenly through the tumor, we take `n_biop` small biopsy samples (`b = 1, 2, ..., n_biop`) using either **chord sampling** (regular points along straight lines passing through the mass) or **radial sampling** (regular points from `x_center` outward to the tumor edge). Full 3D grid biopsy sampling is ignored because it is too invasive in real clinical practice.

For each biopsy sample `b`, we record a spatially tagged data tuple:

```text
Biop_b = (x_coord_b, V_cell_b, { N_b,s : s in Set_live }, VolDead_b, VolECM_b)
```

Total live cells and live cancer cells across all biopsy samples are:

```text
V_cell_biop   = Sum over b = 1 to n_biop of V_cell_b
N_biop_all    = Sum over b = 1 to n_biop of (Sum over s in Set_live of N_b,s)
N_biop_cancer = Sum over b = 1 to n_biop of (Sum over s in Set_cancer of N_b,s)
```

**3. Intuition**

Recording the exact 3D coordinate `x_coord_b` alongside the cell counts is essential. Finding 500 resistant cells near the well-perfused rim has a very different meaning from finding 500 resistant cells buried in the oxygen-poor core. Dead necrotic tissue is recorded separately (`VolDead_b`) and never mixed into live cell counts. Comparing chord sampling against radial sampling is part of the planned error analysis.

**4. Symbol list for Step 2**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `b` | Index of an individual biopsy sample | `1, 2, ..., n_biop` |
| `n_biop` | Total number of biopsy samples collected at `t = 0` | positive integer |
| `Biop_b` | Full recorded data tuple for biopsy sample `b` | tuple |
| `x_coord_b` | 3D spatial coordinate of biopsy sample `b` | 3D point in `D_tumor(0)` |
| `V_cell_b` | Usable cellular volume of biopsy `b` (excluding scaffolding, fat, dead tissue) | volume (e.g., mm^3) |
| `N_b,s` | Count of live cells of state `s` measured in biopsy `b` | integer >= 0 |
| `VolDead_b` | Volume of dead necrotic debris measured in biopsy `b` | volume >= 0 |
| `VolECM_b` | Volume of extracellular matrix scaffolding measured in biopsy `b` | volume >= 0 |
| `V_cell_biop` | Combined cellular volume across all biopsy samples | volume > 0 |
| `N_biop_all` | Total live cells (cancer plus non-cancer) counted across all biopsies | integer >= 0 |
| `N_biop_cancer` | Total live cancer cells counted across all biopsies | integer >= 0 |

---

### Step 3: Estimating Initial Cell Counts

**1. What this step does**

This step combines whole-tumor imaging volume with biopsy cell density to estimate initial total cells and cancer cells, and sets up two estimators (global vs. grid-summed) to be compared mathematically.

**2. The equations**

From MRI or CT scans at `t = 0`, we remove non-cellular scaffolding, fat, and necrotic regions to obtain the total cellular volume of the tumor mass `V_cell_tumor` and the cellular volume `V_cell_i0` inside each tumor grid box `i`.

**Estimator 1 (Global scaling estimator):**

```text
N_est_all_global    = V_cell_tumor * (N_biop_all / V_cell_biop)
N_est_cancer_global = V_cell_tumor * (N_biop_cancer / V_cell_biop)
```

**Estimator 2 (Grid-summed estimator):**

Let `Set_grid_tumor` be the set of grid boxes inside `D_tumor(0)`. For any box `i` directly covered by a biopsy sample, we use the directly measured biopsy counts `N_tot_i(0)` and `N_cancer_i(0)`. For any unsampled box `i`, we estimate local counts either by simple density scaling (`V_cell_i0 * (N_biop_all / V_cell_biop)`) as a baseline or by spatial interpolation (Step 4). Summing across all tumor boxes gives:

```text
N_est_all_grid    = Sum over i in Set_grid_tumor of N_tot_i(0)
N_est_cancer_grid = Sum over i in Set_grid_tumor of N_cancer_i(0)
```

At any time `t`, total resident non-cancer cells and total cancer cells in box `i` satisfy:

```text
N_healthy_i(t) = N_tot_i(t) - N_cancer_i(t)
```

**3. Intuition**

MRI scans can separate structural fat or dead cores from live tissue, but they cannot distinguish individual cancer cells from resident healthy stromal cells. Biopsies tell us how many cells sit in each cubic millimeter and what fraction of them are cancer cells. Comparing the simple global estimator (`N_est_cancer_global`) against the spatially resolved grid-summed estimator (`N_est_cancer_grid`) will tell us how much accuracy spatial heterogeneity adds.

**4. Symbol list for Step 3**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `V_cell_tumor` | Total cellular volume of the tumor mass from imaging at `t = 0` | volume > 0 |
| `V_cell_i0` | Initial cellular volume of grid box `i` from imaging at `t = 0` | volume >= 0 |
| `Set_grid_tumor` | Set of active grid boxes lying inside the tumor at `t = 0` | finite set of indices |
| `N_est_all_global` | Global scaling estimate of total initial live cells in the tumor | >= 0 |
| `N_est_cancer_global` | Global scaling estimate of total initial cancer cells in the tumor | >= 0 |
| `N_est_all_grid` | Grid-summed estimate of total initial live cells in the tumor | >= 0 |
| `N_est_cancer_grid` | Grid-summed estimate of total initial cancer cells in the tumor | >= 0 |
| `N_tot_i(t)` | Total integer live cells (cancer plus resident healthy) in box `i` at time `t` | integer >= 0 |
| `N_cancer_i(t)` | Total integer live cancer cells in box `i` at time `t` | integer >= 0 |
| `N_healthy_i(t)` | Total integer live resident non-cancer cells in box `i` at time `t` | integer >= 0 |

**5. Tiny example**

Suppose the tumor cellular volume on MRI is `V_cell_tumor = 1000 mm^3`. Biopsies cover `V_cell_biop = 10 mm^3` and contain `N_biop_all = 1,000,000` live cells, of which `N_biop_cancer = 700,000` are cancer cells. Then `N_est_all_global = 1000 * (1,000,000 / 10) = 100,000,000` total live cells and `N_est_cancer_global = 70,000,000` cancer cells. 

**6. On which estimator to use**

Always use estimator 2 (grid-summed) for the simulation because it preserves spatial heterogeneity. Estimator 1 (global scaling) is only used for comparison and error analysis.

---

### Step 4: Fixed 3D Grid and Time-0 Initialization

**1. What this step does**

This step divides the 3D tumor and healthy-tissue margin into fixed cuboidal boxes (voxels) and populates all unsampled boxes at time `t = 0` using Imaging-Guided Co-kriging.

**2. The equations**

We partition `D_domain` into fixed, non-overlapping cuboidal grid boxes `i in Set_grid_active(t)` (like 3D pixels in an MRI scan). If the expanding tumor approaches the outer edge of `D_domain`, new healthy-margin boxes are appended to keep a constant healthy buffer.

Each active grid box `i` acts as a spatial agent represented by:

```text
G_i(t) = (Omega_i, V_geom_i, V_phys_i(t), N_vec_i(t), C_vec_i(t), Nbr_i(t))
```

where the integer cell-count vector inside box `i` is:

```text
N_vec_i(t) = ( N_i,s(t) : s in Set_live )
```

and the local chemical concentration vector is:

```text
C_vec_i(t) = ( C_q(t, i) : q in Set_sub )
```

Because biopsies only sample a small subset of boxes, we populate every unsampled box `i` at `t = 0` using **Imaging-Guided Co-kriging** (a spatial statistical interpolation method that combines spatially tagged biopsy measurements `Biop_data = {Biop_1, ..., Biop_n_biop}` with dense 3D MRI/CT imaging covariates `Img_i`, such as perfusion and tissue density, at box center `x_box_i`):

```text
(N_tot_i(0), p_init_i) = CoKriging(x_box_i, Img_i, Biop_data)     (black box in this draft)

N_i,s(0) = Round( N_tot_i(0) * p_init_i,s )   for all s in Set_live

Recompute exact integer totals after rounding:
N_cancer_i(0)  = Sum over s in Set_cancer of N_i,s(0)
N_healthy_i(0) = Sum over s in Set_healthy of N_i,s(0)
N_tot_i(0)     = N_cancer_i(0) + N_healthy_i(0)

Initial lagged death counts at t = 0:
TrueDeath_i,s(0, mode) = 0     for all i, s, and mode
```

with compositional constraints enforced so predicted state fractions stay valid in every box:

```text
p_init_i,s >= 0   for all s in Set_live
Sum over s in Set_live of p_init_i,s = 1
```

For boxes directly covered by a biopsy sample, measured biopsy counts are used directly.

**3. Intuition**

Boxes closer to each other and sharing similar blood perfusion on MRI tend to have similar cell populations. Using Imaging-Guided Co-kriging uses both physical proximity and scan features to reconstruct the full 3D initial tumor map at `t = 0`. Using compositional handling ensures interpolated clone fractions never become negative and always sum to 1. In this draft, `CoKriging(...)` is treated as a black box; its exact covariance formulas and error bounds are planned work.

Every box `i` is chosen small enough that cell locations inside a single box do not matter (well-mixed within one box, heterogeneous across different boxes). Because boxes stay fixed in space, `Omega_i` and `V_geom_i` never stretch or shrink; they only change when we intentionally split or merge boxes in Step 14.

**4. Symbol list for Step 4**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `Set_grid_active(t)` | Set of all currently active leaf grid box indices at time `t` | finite set of indices |
| `G_i(t)` | Complete state tuple of grid box `i` at time `t` | tuple |
| `Omega_i` | Fixed 3D spatial boundary and position of box `i` | 3D cuboidal box |
| `x_box_i` | 3D center coordinate of box `i` | 3D point in `D_domain` |
| `V_geom_i` | Fixed geometric volume of box `i` | volume > 0 |
| `V_phys_i(t)` | Actual physical volume of tissue contents inside box `i` at time `t` | volume >= 0 |
| `N_vec_i(t)` | Vector of integer live cell counts across all states in box `i` | vector of integers >= 0 |
| `N_i,s(t)` | Integer count of live cells in state `s` inside box `i` at time `t` | integer >= 0 |
| `C_vec_i(t)` | Vector of local concentrations of all modeled substances in box `i` | vector of values >= 0 |
| `Nbr_i(t)` | Set of active boxes sharing a face with box `i` at time `t` | subset of `Set_grid_active(t)` |
| `Img_i` | Vector of MRI/CT imaging features (e.g., perfusion, density) in box `i` | real vector |
| `Biop_data` | Full collection of spatially tagged biopsy records `{Biop_1, ..., Biop_n_biop}` | set of tuples |
| `p_init_i,s` | Interpolated initial fraction of live cells in state `s` inside box `i` | `[0, 1]` |

---

### Step 5: Cell States

**1. What this step does**

This step defines the discrete state space for live cancer cells, live resident healthy cells, death outcomes, and valid daughter-cell pairs produced by cell division.

**2. The equations**

Each live cancer cell belongs to a discrete state `s` in `Set_cancer`, defined by a 5-tuple:

```text
s = (dmg_DNA, dmg_phys, phase, clone, mat)   in Set_cancer
```

where:

```text
dmg_DNA  in {0, 1, ..., max_DNA}        (DNA / genomic damage level)
dmg_phys in {0, 1, ..., max_phys}       (physical / membrane / organelle damage level)
phase    in {G0, G1, S, G2M, sen}       (cell-cycle phase; sen = irreversible senescence)
clone    in Set_clones                  (dominant genetic mutation combination)
mat      in {0, 1, ..., max_mat}        (0 = stem-like/immature, max_mat = terminally mature)
```

Resident non-cancer tissue cells (normal organ cells, stromal fibroblasts, endothelial cells) inside both tumor boxes and healthy-margin boxes belong to a disjoint live state set `Set_healthy`:

```text
s = (dmg_DNA, dmg_phys, phase, lineage, mat)   in Set_healthy
```

where `lineage in Set_lineages` identifies the normal cell type. Resident healthy cells obey four biological rules:
1. No malignant mutation (`Prob1_i(mutation | s) = 0`) and no dedifferentiation (`mat -> mat - 1` has hazard `0`); daughter cells always keep the parent's `lineage`.
2. Strict contact inhibition so healthy cells stay mostly in `G0` quiescence under normal tissue packing.
3. Endogenous immune self-tolerance (`alpha_imm(lineage) = 0`), while allowing optional small CAR-T target expression (`alpha_CAR(lineage) >= 0`) to capture local on-target bystander harm.
4. Continuous immune pools (`Mac_i`, `E_iA`, `E_iX`, `E_CAR_iA`, `E_CAR_iX`) are governed by ODEs (Steps 11, 18, 19) and are EXCLUDED from `Set_healthy` so they are never double-counted or double-killed.

Define the combined live state space, death outcomes, single-cell space, daughter-tuple space, and full target space:

```text
Set_live   = Set_cancer U Set_healthy
Set_death  = { (death, mode) : mode in {apoptosis, necrosis, ablation_necrosis, rad_death, immune_lysis} }
Set_single = Set_live U Set_death
Set_tuple  = { (s_d1, s_d2) : s_d1 in Set_live, s_d2 in Set_live, valid under sparsity rules below }
Set_total  = Set_single U Set_tuple
```

Define the subset of senescent states (used for SASP secretions in Step 17):

```text
Set_sen = { s in Set_live : phase(s) = sen }
```

**Sparsity rules for `Set_tuple` (preventing state-space blow-up):**
When a parent cell in state `s = (dmg_DNA, dmg_phys, G2M, clone, mat)` divides into daughters `(s_d1, s_d2)`:
1. Both daughters reset to `phase = G1` (or `G0` under severe stress).
2. At most one single-step genetic mutational jump is allowed per division across the daughter pair (so daughter clones are restricted to `clone` or immediate 1-step mutant neighbors of `clone`).
3. Each daughter's maturity changes by at most `+1`, meaning `mat(s_d1)` and `mat(s_d2)` each belong to `{mat, min(mat + 1, max_mat)}`. (This captures symmetric self-renewal `(mat, mat)`, asymmetric division `(mat, mat + 1)`, and symmetric differentiation `(mat + 1, mat + 1)`.)

For convenience, total live cancer cells of a specific genetic clone in box `i` are:

```text
N_i,clone(t) = Sum over s in Set_cancer with clone(s) = clone of N_i,s(t)
N_cancer_i(t) = Sum over s in Set_cancer of N_i,s(t)
N_healthy_i(t) = Sum over s in Set_healthy of N_i,s(t)
N_tot_i(t) = N_cancer_i(t) + N_healthy_i(t)
```

**3. Intuition**

Replacing a single damage number and non-Markovian drug history with two small damage axes (`dmg_DNA`, `dmg_phys`, e.g., 0 to 3 each) keeps the model strictly Markovian under multi-drug therapy. A membrane-damaging drug raises `dmg_phys` (fast death or fast recovery), while a DNA-damaging drug or radiation raises `dmg_DNA` (slow repair, cycle arrest, senescence, or delayed death during division). Including cell-cycle `phase` and `mat` lets cycle-specific drugs target `S` or `G2M` while stem-like `mat = 0` and resting `G0` cells act as realistic drug-tolerant survivors. Restricting daughter tuples to single-step mutations stops the pair space from blowing up quadratically.

**4. Symbol list for Step 5**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `s, s_next` | Discrete cell state index (source `s in Set_live`, target `s_next in Set_total`) | discrete state |
| `dmg_DNA` | Discrete genomic / DNA damage level | `0, 1, ..., max_DNA` |
| `dmg_phys` | Discrete physical / membrane / organelle damage level | `0, 1, ..., max_phys` |
| `max_DNA` | Maximum discrete levels of DNA damage | small positive integers (e.g., 2 or 3) |
| `max_phys` | Maximum discrete levels of physical damage | small positive integers (e.g., 2 or 3) |
| `phase` | Discrete cell-cycle phase | `{G0, G1, S, G2M, sen}` |
| `clone` | Dominant cancer mutation combination label | element of `Set_clones` |
| `lineage` | Resident healthy tissue cell type label | element of `Set_lineages` |
| `mat` | Discrete cellular maturity level (0 = stem-like, `max_mat` = mature) | `0, 1, ..., max_mat` |
| `mode` | Death pathway label | `{apoptosis, necrosis, ablation_necrosis, rad_death, immune_lysis}` |
| `Set_cancer` | Sets of live cancer states | finite sets |
| `Set_healthy` | Sets of live resident healthy states | finite sets |
| `Set_live` | Set of all live states (`Set_cancer U Set_healthy`) | finite sets |
| `Set_sen` | Set of senescent states | finite sets |
| `Set_death` | Set of death outcome states `(death, mode)`| finite sets |
| `Set_single` | `Set_live U Set_death` | finite sets |
| `Set_tuple` | Set of valid daughter-cell pairs `(s_d1, s_d2)` | finite sets |
| `Set_total` | `Set_single U Set_tuple` | finite sets |
| `N_i,clone(t)` | Total live cancer cells belonging to genetic clone `clone` in box `i` | integer >= 0 |

---

### Step 6: Cell Fate as a Three-Stage Markov Chain

**1. What this step does**

This step breaks every cell transition over one discrete time step `[t1, t2]` into three exact conditional stages using the probability chain rule, making transitions interpretable and keeping parameter tables manageable.

**2. The equations**

Instead of specifying one giant flat transition matrix `Trans_i(s, s_next)` directly, every live cell in state `s = (dmg_DNA, dmg_phys, phase, clone_or_lin, mat)` undergoes up to three conditional stages:

**Stage 1: Macro-event `e1`**

```text
e1 in {no_change, damage_change, cycle_change, mat_change, mutation, reproduce, death}
```

The biological rules for each macro-event are:
- `no_change`: Cell remains in exact state `s` (no state-changing event occurred over `[t1, t2]`).
- `damage_change`: Same `phase`, `clone`/`lineage`, and `mat`; under small `dt`, at most one damage axis changes by `+1` or `-1` (net damage or repair. If necessary, you can also do +2,+1,-1,-2 and so on. It all depends on parameter budgeting), so `(dmg_DNA_new, dmg_phys_new) != (dmg_DNA, dmg_phys)`.
- `cycle_change`: Same `(dmg_DNA, dmg_phys)`, `clone`/`lineage`, and `mat`; moves `phase` along allowed cycle transitions:
  - From `G0`: valid next phases are `{G1, sen}`.
  - From `G1`: valid next phases are `{G0, S, sen}`.
  - From `S`: valid next phases are `{G2M, sen}`.
  - From `G2M`: valid next phases are `{G1, sen}` (arrest/slippage without division, or senescence).
  - From `sen`: `cycle_change` is forbidden (irreversible senescence; hazard = `0`).
- `mat_change`: Same `(dmg_DNA, dmg_phys)`, `phase`, and `clone`/`lineage`; changes maturity by 1 step without division (`mat -> mat + 1` for normal maturation, or optional `mat -> mat - 1` for reversible cancer plasticity; `mat -> mat - 1` has hazard `0` for `Set_healthy`).
- `mutation`: Permanent genetic change (`clone -> clone_new != clone`, forbidden for `Set_healthy`), keeping `phase` and `mat` fixed while updating damage in Stage 3.
- `reproduce`: Parent cell is replaced by two daughter cells `(s_d1, s_d2) in Set_tuple`. Allowed ONLY from `phase = G2M` (hazard = `0` for `G0`, `G1`, `S`, `sen`, and `0` or strongly reduced at `mat = max_mat`).
- `death`: Cell leaves the live population via a specific death pathway `mode` (natural death, drug death, mitotic catastrophe, immune lysis, or slow senescent death). Dead cells are NOT simulated in future Markov steps.

**Stage 2: Conditional intermediate outcome `e2` given `(s, e1)`**
- If `e1 = no_change`: No draw needed (`s_next = s` with probability 1).
- If `e1 = damage_change`: Draw new damage pair `e2 = (dmg_DNA_new, dmg_phys_new) != (dmg_DNA, dmg_phys)` from valid 1-step neighbors. No Stage 3 needed.
- If `e1 = cycle_change`: Draw new phase `e2 = phase_new` from the valid branch set for `phase(s)` (including `sen`). No Stage 3 needed (damage stays unchanged).
- If `e1 = mat_change`: Draw `e2 = mat_new` in `{mat - 1, mat + 1}` (whichever are valid for state `s`). No Stage 3 needed (damage stays unchanged).
- If `e1 = death`: Draw death pathway `e2 = mode` in `{apoptosis, necrosis, immune_lysis}` (or other active biological death modes). No Stage 3 needed.
- If `e1 = mutation`: Draw new clone `e2 = clone_new != clone`. Proceeds to Stage 3.
- If `e1 = reproduce`: Draw daughter clone-maturity-phase pair `e2 = ((clone_d1, mat_d1, phase_d1), (clone_d2, mat_d2, phase_d2))` **jointly as a tuple** (because the two daughters are NOT independent). Proceeds to Stage 3.

**Stage 3: Damage state update (ONLY for `mutation` and `reproduce`)**
- If `e1 = mutation`: Draw new damage pair `(dmg_DNA_new, dmg_phys_new)` given `(s, mutation, clone_new)` and combine with `clone_new` to form `s_next`.
- If `e1 = reproduce`: Draw daughter damage pairs `((dmg_DNA_d1, dmg_phys_d1), (dmg_DNA_d2, dmg_phys_d2))` given `(s, reproduce, e2)` and combine with `e2` to form `s_next = (s_d1, s_d2)`.

**Exact Chain-Rule Composition:**

```text
Trans_i(s, s_next) =
  Prob1_i(no_change | s)                                                        if s_next = s
  Prob1_i(e1 | s) * Prob2_i(e2 | s, e1)                                         if e1 in {damage_change, cycle_change, mat_change, death}
  Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) * Prob3_i(s_next | s, e1, e2)           if e1 in {mutation, reproduce}
```

Sum constraint for every live state `s in Set_live`:

```text
Sum over s_next in Set_total of Trans_i(s, s_next) = 1
```

**3. Intuition**

Splitting one big transition into three conditional stages is exact, not an approximation. It follows the standard probability rule `P(A and B and C) = P(A) * P(B | A) * P(C | A, B)`. Placing senescence (`sen`) as a branch inside `cycle_change` keeps the cell-cycle states cleanly unified. Keeping `cycle_change` and `mat_change` separate from damage updates prevents unnecessary parameter duplication, while drawing daughter traits jointly as a tuple preserves real biological correlations during cell division.

**4. Symbol list for Step 6**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `e1` | Stage 1 macro-event label | `{no_change, damage_change, cycle_change, mat_change, mutation, reproduce, death}` |
| `e2` | Stage 2 conditional outcome given `(s, e1)` | damage pair, phase, mat, mode, clone, or daughter tuple |
| `Trans_i(s, s_next)` | Full one-step transition probability from `s` to `s_next` in box `i` | `[0, 1]` |
| `Prob1_i(e1 \| s)` | Stage 1 probability of macro-event `e1` from state `s` in box `i` | `[0, 1]` |
| `Prob2_i(e2 \| (s, e1))` | Stage 2 probability of outcome `e2` given `(s, e1)` in box `i` | `[0, 1]` |
| `Prob3_i(s_next \| (s, e1, e2))` | Stage 3 probability of final state `s_next` given `(s, e1, e2)` in box `i` | `[0, 1]` |

---

### Step 7: Hazard Rates and Single-Step Transition Probabilities

**1. What this step does**

This step converts continuous local chemical concentrations (drugs, oxygen, nutrients, acid, lysis) into continuous-time hazard rates, and integrates them over `[t1, t2]` to produce exact, properly normalized Stage 1, Stage 2, and Stage 3 probabilities.

**2. The equations**

**a) Saturating Hill Response and Healthy-Baseline Centering**

For every modeled substance `q in Set_sub` inside grid box `i` at time `t`, define its dimensionless saturating Hill response:

```text
h_q(t, i) = ( C_q(t, i)^hill_q ) / ( C_q(t, i)^hill_q + EC50_q^hill_q )
```
To ensure baseline natural rates `haz0` represent a cell under normal healthy blood conditions with zero drugs:
- For dynamic substances (`q in Set_sub_dyn`): set `h_ref_q = 0`.
- For homeostatic and endogenous substances (q in Set_sub_homeo U Set_sub_endo): set `h_ref_q = ( C_homeo_q^hill_q ) / ( C_homeo_q^hill_q + EC50_q^hill_q )`
  
  *(Note: when C_homeo_q = 0, such as MMP and lysis, this gives h_ref_q = 0 automatically; when C_homeo_q > 0, such as O2, glucose, and acid, it gives the exact normal blood baseline.)*

Define the centered shift `dh_q(t, i)` (for multiplicative modulation) and the non-negative additive drive `h_add_q(t, i)` (0 at healthy drug-free baseline):

```text
dh_q(t, i) = h_q(t, i) - h_ref_q

h_add_q(t, i) = h_q(t, i)                          if q in Set_sub_dyn
h_add_q(t, i) = max( 0, h_ref_q - h_q(t, i) )      if q in Set_sub_homeo   (hypoxia / starvation deficit)
h_add_q(t, i) = max( 0, h_q(t, i) - h_ref_q )      if q in Set_sub_endo    (excess above baseline; equals h_q when C_homeo_q = 0)
```

*(Blanket Hill notation: Tissue- and immune-specific Hill responses used later -- h_Mac_q, h_u,q, h_E_q, h_CAR_q, h_mem_q -- follow this exact same Hill formula using that tissue or immune class's own EC50 and hill parameters.)*

**b) General Chemical Hazard Rate Formula (Multiplicative + Additive + 2-Way Interactions)**

For any Stage 1 state-changing event `e1 != no_change` from live state `s` in box `i`, the chemical-driven hazard rate is:

```text
haz1_chem_i(s, e1, t) =
    haz0(s, e1) * exp( Sum over q in Set_sub of [ Beta_mult(s, e1, q) * dh_q(t, i) ]
                       + Sum over q < r in Set_sub of [ Beta_int(s, e1, q, r) * dh_q(t, i) * dh_r(t, i) ] )
  + max(0, Sum over q in Set_sub of [ Add_haz(s, e1, q) * h_add_q(t, i) ]
           + Sum over q < r in Set_sub of [ Add_int(s, e1, q, r) * h_add_q(t, i) * h_add_r(t, i) ])
```

*(Sign note for Beta_int: Because dh_q < 0 for hypoxia/starvation deficits while dh_r > 0 for drugs, the product dh_q * dh_r is negative for a deficit-drug pair, so the sign of Beta_int must be interpreted accordingly. Alternatively, replace dh_q with -h_add_q inside deficit interaction terms.)*

*(Note: Higher-order 3-way or 4-way interactions follow the same pattern if needed; set interaction terms to `0` for non-interacting substances.)*

**c) Coupling Crowding (Step 12) and Immune Killing (Steps 18 and 19) into Effective Hazards**

Before computing Stage 1 probabilities, apply the local mechanical crowding factor `phi_crowd_i(s, t)` (Step 12) and immune-killing hazards `haz_death_Tcell_i(s, t)` and `haz_death_CAR_i(s, t)` (Steps 18 and 19):

```text
For e1 = reproduce (valid only when phase(s) = G2M):
  haz1_i(s, reproduce, t) = haz1_chem_i(s, reproduce, t) * phi_crowd_i(s, t)

For e1 = cycle_change (built from valid next-phase sub-hazards so crowding throttles G0 -> G1 and G1 -> S):
  For each valid phase_next from phase(s):
    haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(s, cycle_change, phase_next, t) * phi_crowd_i(s, t)
                                      if (phase(s) = G0 and phase_next = G1) or (phase(s) = G1 and phase_next = S)
    haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(s, cycle_change, phase_next, t)
                                      otherwise (e.g., G1 -> G0, G1 -> sen, S -> G2M, G2M -> G1)
  haz1_i(s, cycle_change, t) = Sum over valid phase_next of haz_cyc_sub_i(s, phase_next, t)

For e1 = death:
  haz1_i(s, death, t) = haz1_chem_i(s, death, t) + haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)

For e1 in {damage_change, mat_change, mutation}:
  haz1_i(s, e1, t) = haz1_chem_i(s, e1, t)
```

**d) Stage 1 Competing-Risks Survival Integral over `[t1, t2]`**

Assuming `dt = t2 - t1` is small enough that a cell makes at most one state-changing jump per step (single-jump approximation, `HazTot_i * dt << 1`):

```text
HazTot_i(s, t) = Sum over e1 in {damage_change, cycle_change, mat_change, mutation, reproduce, death} of haz1_i(s, e1, t)

Surv_i(s, t1, t) = exp( - Integral from u = t1 to t of HazTot_i(s, u) du )

Prob1_i(e1 | s)        = Integral from t = t1 to t2 of [ haz1_i(s, e1, t) * Surv_i(s, t1, t) ] dt
                         for each e1 != no_change

Prob1_i(no_change | s) = Surv_i(s, t1, t2)
```

Check: Because `d/dt Surv_i(s, t1, t) = -HazTot_i(s, t) * Surv_i(s, t1, t)`, summing all Stage 1 probabilities gives `(1 - Surv_i(s, t1, t2)) + Surv_i(s, t1, t2) = 1` identically.

**e) Stage 2 Decoupled Instantaneous Weights and Conditional Probabilities**

For any Stage 1 event `e1 != no_change`, let `Set_out2(s, e1)` be the set of valid Stage 2 outcomes `e2`. Define a decoupled positive rate `rate2_i(s, e1, e2, t)` using the same Hill-response formula (for `cycle_change`, set `rate2_i(s, cycle_change, phase_next, t) = haz_cyc_sub_i(s, phase_next, t)`). Normalize at time `t` to get instantaneous weights that sum to 1:

```text
weight2_i(e2 | s, e1, t) = rate2_i(s, e1, e2, t) / ( Sum over e2_prime in Set_out2(s, e1) of rate2_i(s, e1, e2_prime, t) )
```

Average `weight2_i` over the exact conditional time at which Stage 1 event `e1` happened inside `[t1, t2]`:

```text
Prob2_i(e2 | s, e1) =
    [ Integral from t = t1 to t2 of ( weight2_i(e2 | s, e1, t) * haz1_i(s, e1, t) * Surv_i(s, t1, t) ) dt ]
    / Prob1_i(e1 | s)
```

Special rule for e1 = death (coupling Stage 2 death modes to immune killing):

Let Set_out2_chem(s, death) = {apoptosis, necrosis} be the non-immune biological death modes, with chemical rates rate2_chem_i(s, death, mode, t) summing to R_chem_death(t).

Define normalized chemical mode weights:

```text
  w2_chem_i(mode | s, t) = rate2_chem_i(s, death, mode, t) / R_chem_death(t)   (0 if R_chem_death = 0)
```

Set the effective Stage 2 death-mode rates as:

```text
  rate2_i(s, death, mode, t)         = haz1_chem_i(s, death, t) * w2_chem_i(mode | s, t)   for mode in {apoptosis, necrosis}
  rate2_i(s, death, immune_lysis, t) = haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

*(Check: These rates sum identically to haz1_i(s, death, t). When no immune cells kill in box i, Prob2_i(immune_lysis | s, death) = 0 strictly.)*

Zero-probability guard (Steps 7e and 7f):
``Prob2_i(e2 | s, e1)`` is evaluated ONLY when ``Prob1_i(e1 | s) > 0``, and ``Prob3_i(s_next | s, e1, e2)`` is evaluated ONLY when ``Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) > 0``. Whenever ``Prob1_i(e1 | s) = 0`` (e.g., reproduce outside G2M or mutation on Set_healthy), set ``Trans_i(s, s_next) = 0`` directly without dividing by zero.

**f) Stage 3 Decoupled Instantaneous Weights (Only for `mutation` and `reproduce`)**

For `e1 in {mutation, reproduce}` and chosen Stage 2 outcome `e2`, let `Set_out3(s, e1, e2)` be the set of valid final states `s_next`. Define a decoupled positive rate `rate3_i(s, e1, e2, s_next, t)` and normalize at time `t`:

```text
weight3_i(s_next | s, e1, e2, t) =
    rate3_i(s, e1, e2, s_next, t) / ( Sum over y in Set_out3(s, e1, e2) of rate3_i(s, e1, e2, y, t) )
```

Average `weight3_i` over the conditional event time of `(e1, e2)`:

```text
Prob3_i(s_next | s, e1, e2) =
    [ Integral from t = t1 to t2 of ( weight3_i(s_next | s, e1, e2, t) * weight2_i(e2 | s, e1, t) * haz1_i(s, e1, t) * Surv_i(s, t1, t) ) dt ]
    / ( Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) )
```

**Exact Product Cancellation:** Multiplying Stage 1 * Stage 2 * Stage 3 cancels the denominators cleanly and recovers the exact continuous-time transition integral:

```text
Trans_i(s, s_next) = Integral from t = t1 to t2 of
                     [ haz1_i(s, e1, t) * weight2_i(e2 | s, e1, t) * weight3_i(s_next | s, e1, e2, t) * Surv_i(s, t1, t) ] dt
```

*(Note on why there is no "no_change" in Stage 2 or Stage 3: Stage 1 asks whether any alarm clock rings during `[t1, t2]`, leaving probability `Surv_i(s, t1, t2)` that none rings. Stages 2 and 3 condition on an event `e1` having already happened at time `t`, so the cell must pick one valid outcome and there is no second waiting-time clock. Because `weight2_i` and `weight3_i` sum to 1 at every `t`, `Prob2_i` and `Prob3_i` automatically sum to 1 with zero leftover mass.)*

**3. Intuition**

The hazard equation splits into two clear biological mechanisms. The multiplicative part (`haz0 * exp(...)`) speeds up or slows down natural processes (such as nutrients boosting division or drugs slowing DNA repair) while staying strictly positive. Here `exp(0) = 1` is neutral, so at healthy drug-free conditions the baseline rate `haz0` stays unchanged.

The additive part (`max(0, Sum Add_haz * h_add_q + Sum Add_int * h_add_q * h_add_r)`) adds new parallel pathways that never occur naturally (`haz0 = 0`, such as direct drug-induced membrane rupture). We do NOT wrap this additive part inside a bare `exp(...)`, because `exp(0) = 1` would inject a fake hazard of `1` even when no drug is present. Instead, `h_add_q` is already a saturating Hill curve from `0` to `1`, so `Add_haz * h_add_q` directly follows the standard pharmacology Emax law, where `Add_haz` is the maximum hazard rate of substance `q` at full saturation. In competing-risks math, independent parallel pathways simply add their hazard rates together.

For two drugs acting together, the pairwise term `Add_int * h_add_q * h_add_r` captures synergy (`> 0`) or antagonism (`< 0`), and `max(0, ...)` ensures strong antagonism never creates a negative hazard. This linear pairwise interaction is an empirical modeling choice (for example, one could instead write a smooth multiplicative interaction `Add_haz * h_add_q * exp(Sum G_int * h_add_r)`, which matches the same single-drug Emax law and agrees to first order for small interactions, differing only in how smoothly strong antagonism approaches zero). We use the `max(0, ...)` form here because it is symmetric across drug pairs, uses fewer parameters, and mirrors the pairwise structure of the multiplicative term.

Integrating hazards over `[t1, t2]` means fast drug spikes and wash-outs inside a time step are captured accurately instead of using a single frozen snapshot.

*[See term-by-term equation intuition ->](#intuition-for-step-7-hazard-rates-and-single-step-transition-probabilities)*

**4. Symbol list for Step 7**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `h_q(t, i)` | Saturating Hill response of substance `q` in box `i` at time `t` | `[0, 1]` |
| `EC50_q` | Half-maximal effective concentration of substance `q` | concentration > 0 |
| `hill_q` | Hill steepness exponent of substance `q` | > 0 |
| `h_ref_q` | Physiological baseline Hill response (`0` for dynamic and zero-baseline endogenous; physiological baseline for homeostatic and buffered endogenous like acid) | `[0, 1]` |
| `dh_q(t, i)` | Centered Hill shift `h_q(t, i) - h_ref_q` for multiplicative modulation | `[-1, 1]` |
| `h_add_q(t, i)` | Non-negative additive drive (0 at healthy drug-free baseline) | `[0, 1]` |
| `haz0(s, e1)` | Baseline natural hazard rate of event `e1` from state `s` under healthy conditions | `>= 0` (1 / time) |
| `Beta_mult(s, e1, q)` | Multiplicative sensitivity of `(s, e1)` to substance `q` | real number |
| `Beta_int(s, e1, q, r)` | 2-way multiplicative interaction (synergy > 0, antagonism < 0) between `q` and `r` | real number |
| `Add_haz(s, e1, q)` | Maximum direct additive hazard rate induced by substance `q` | `>= 0` (1 / time) |
| `Add_int(s, e1, q, r)` | 2-way additive interaction between `q` and `r` | real number |
| `haz1_chem_i(s, e1, t)` | Chemical-driven Stage 1 hazard rate before crowding/immune hooks | `>= 0` (1 / time) |
| `haz1_i(s, e1, t)` | Effective Stage 1 hazard rate including crowding and immune killing | `>= 0` (1 / time) |
| `haz_cyc_sub_i` | Sub-hazard for each valid next cell-cycle phase inside `cycle_change` | `>= 0` (1 / time) |
| `HazTot_i(s, t)` | Total exit hazard rate from state `s` in box `i` | `>= 0` (1 / time) |
| `Surv_i(s, t1, t)` | Survival probability that no Stage 1 event happens in `[t1, t]` | `(0, 1]` |
| `rate2_i` | Stage 2 decoupled positive rate | `>= 0` |
| `weight2_i` | Stage 2 normalized instantaneous weight | `[0, 1]` |
| `rate3_i` | Stage 3 decoupled positive rate | `>= 0` |
| `weight3_i` | Stage 3 normalized instantaneous weight | `[0, 1]` |

---

### Step 8: Fast Cell Counting with Multinomial Draws

**1. What this step does**

This step aggregates identical cells in each grid box into fast Multinomial probability draws instead of simulating individual cells one by one, and computes exact local births, deaths, inflows, outflows, mean, and variance.

**2. The equations**

Conditional on the state counts and substance trajectories at the start of `[t1, t2]`, transition probabilities `Trans_i(s, s_next)` are fixed for the step, and individual cells jump independently.

For each individual cell `c_idx = 1, ..., N_i,s(t1)` starting in live state `s`, its one-hot outcome indicator vector follows a 1-trial Multinomial distribution:

```text
Ind_i(s, c_idx) ~ Multinomial( 1, (Trans_i(s, y) : y in Set_total) )
```

Summing `Ind_i(s, c_idx)` over all `N_i,s(t1)` cells in state `s` collapses millions of cells into a single Multinomial draw per starting state `s`:

```text
Count_i(s, :) = Sum over c_idx = 1 to N_i,s(t1) of Ind_i(s, c_idx)
              ~ Multinomial( N_i,s(t1), (Trans_i(s, y) : y in Set_total) )
```

and the vectors `Count_i(s, :)` are mutually independent across different starting states `s in Set_live`.

Define the reward function `rew(s -> s_next, s_target)` as the number of live cells of state `s_target` produced when one cell makes the transition `s -> s_next`:

```text
rew(s -> s_next, s_target) =
  1   if s_next in Set_live and s_next = s_target
  2   if s_next = (s_d1, s_d2) in Set_tuple and s_d1 = s_target and s_d2 = s_target
  1   if s_next = (s_d1, s_d2) in Set_tuple and exactly one of s_d1, s_d2 equals s_target
  0   otherwise (including all death outcomes)
```

The new local integer count of live state `s_target` inside box `i` after Markov transitions (and before spatial migration in Step 12) is:

```text
N_i,s_target_local(t2) = Sum over s in Set_live of Sum over s_next in Set_total of
                         [ rew(s -> s_next, s_target) * Count_i(s, s_next) ]
```

**Exact Conditional Mean and Variance:**

Because `Count_i(s, :)` are independent across `s in Set_live`, the conditional expectation and conditional variance given the start-of-step state at `t1` are closed-form:

```text
E_s_target(s) = Sum over s_next in Set_total of [ rew(s -> s_next, s_target) * Trans_i(s, s_next) ]

E[ N_i,s_target_local(t2) | t1 ] = Sum over s in Set_live of [ N_i,s(t1) * E_s_target(s) ]

Var[ N_i,s_target_local(t2) | t1 ] =
    Sum over s in Set_live of
    [ N_i,s(t1) * ( Sum over s_next in Set_total of [ rew(s -> s_next, s_target)^2 * Trans_i(s, s_next) ] - E_s_target(s)^2 ) ]
```

We keep both the random stochastic draw `N_i,s_target_local(t2)` (essential when rare resistant clones have small counts like 1 to 10 cells) and the mean-field version `E[N_i,s_target_local(t2) | t1]` (useful for fast deterministic inference).

**Exact Birth, Death, Inflow, and Outflow Bookkeeping:**

When a parent cell divides, the parent is removed and two daughters are born. Separating true cell deaths by pathway `mode` from dividing parents gives exact accounting for downstream volume (Step 11) and immune priming (Step 18):

```text
TrueDeath_i,s(t2, mode) = Count_i(s, (death, mode))
DivParent_i,s(t2)       = Sum over y in Set_tuple of Count_i(s, y)

Birth_i,s(t2)     = Sum over s_src in Set_live of Sum over y in Set_tuple of [ rew(s_src -> y, s) * Count_i(s_src, y) ]
Death_out_i,s(t2) = ( Sum over mode of TrueDeath_i,s(t2, mode) ) + DivParent_i,s(t2)
In_i,s(t2)        = Sum over s_src in Set_live with s_src != s of Count_i(s_src, s)
Out_i,s(t2)       = Sum over s_dst in Set_live with s_dst != s of Count_i(s, s_dst)
```

These satisfy the exact local population balance identity:

```text
N_i,s_local(t2) = N_i,s(t1) + Birth_i,s(t2) - Death_out_i,s(t2) + In_i,s(t2) - Out_i,s(t2)
```

**3. Intuition**

Running a random number generator for every cell in a 10-billion-cell tumor is impossible. Grouping identical cells in a box into one Multinomial draw per state gives the EXACT same probability distribution in a tiny fraction of a second, whether a box has 5 cells or 5 million cells. Keeping `TrueDeath_i,s(t2, mode)` strictly separate from `DivParent_i,s(t2)` ensures that a dividing parent is never mistaken for a dead cell that creates necrotic debris or triggers immune alarms.

*[See term-by-term equation intuition ->](#intuition-for-step-8-fast-cell-counting-with-multinomial-draws)*

**4. Symbol list for Step 8**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `Ind_i(s, c_idx)` | One-hot transition indicator vector for cell `c_idx` starting in state `s` | vector of 0s and one 1 |
| `Count_i(s, s_next)` | Number of cells in box `i` transitioning from `s` to `s_next` in `[t1, t2]` | integer >= 0 |
| `rew(s -> s_next, s_target)` | Number of live cells of state `s_target` produced by `s -> s_next` | `{0, 1, 2}` |
| `N_i,s_local(t2)` | Count of state `s` in box `i` after local Markov step and before migration | integer >= 0 |
| `E_s_target(s)` | Expected number of `s_target` cells produced by one cell starting in `s` | `[0, 2]` |
| `TrueDeath_i,s(t2, mode)` | Count of state `s` cells that truly died via `mode` (excludes dividing parents) | integer >= 0 |
| `DivParent_i,s(t2)` | Count of state `s` parent cells that divided during `[t1, t2]` | integer >= 0 |
| `Birth_i,s(t2)` | Count of new state `s` daughter cells born inside tuples during `[t1, t2]` | integer >= 0 |
| `Death_out_i,s(t2)` | Count of state `s` cells lost to true death or replaced as dividing parents | integer >= 0 |
| `In_i,s(t2)` | Count of cells transitioning into state `s` from other live states (no birth) | integer >= 0 |
| `Out_i,s(t2)` | Count of state `s` cells transitioning out to other live states (no death/birth) | integer >= 0 |

**5. Tiny example**

Suppose box `i` starts with `N_i,s(t1) = 100` cells in a dividing `G2M` state `s`, with probabilities `Trans_i(s, s) = 0.50` (no change), `Trans_i(s, (s_G1, s_G1)) = 0.30` (normal division into two `G1` daughters), and `Trans_i(s, (death, apoptosis)) = 0.20`. Instead of 100 separate draws, we run one `Multinomial(100, (0.50, 0.30, 0.20))` draw, yielding for example `(52, 28, 20)`. Then `52` stay in `s`, `DivParent_i,s = 28`, `TrueDeath_i,s(apoptosis) = 20`, and `Birth_i,s_G1 = 2 * 28 = 56` new `G1` daughters enter state `s_G1`.

---

### Step 9: Drug and Substance Transport (PK)

**1. What this step does**

This step tracks how drugs, active metabolites, oxygen, nutrients, and tumor-made molecules move between the bloodstream, the rest of the body, and every 3D grid box over continuous time.

**2. The equations**

We divide the whole body and tumor grid into compartments:
- `c`: central compartment (blood plasma and highly perfused organs plus well-perfused tumor boxes).
- `c_non`: central compartment excluding the tumor.
- `p_body`: peripheral body tissues excluding the tumor (less perfused organs and tissues).
- `Set_Nc`: subset of active grid boxes that are well perfused (high blood flow).
- `Set_Np`: subset of active grid boxes that are poorly perfused (low blood flow).

Define the compartment sets:

```text
Set_Sc   = {c, c_non} U Set_Nc
Set_Sp   = {p_body} U Set_Np
Set_comp = {p_body, c, c_non} U Set_grid_active(t)
```

For any substance `q in Set_sub` and any compartment `comp in Set_comp`, amount `Amt_q(t, comp)`, concentration `C_q(t, comp)`, and apparent distribution volume `AV_q(comp)` are linked by:

```text
Amt_q(t, comp) = C_q(t, comp) * AV_q(comp)
C_q(t, comp)   = Amt_q(t, comp) / AV_q(comp)
```

**Geometry link and conservation constraints (between clinical scans):**

For each fixed grid box `i`, apparent volume scales with fixed box volume `V_geom_i`. We separate box-to-box shared-face diffusion (`k_diff_q(i, j)` for `j in Nbr_i(t)`, using harmonic mean diffusivity `D_eff_q_ij`) from direct capillary blood-to-box exchange (`k_vasc_q(i)`):

```text
AV_q(i)        = K_part_q(i) * V_geom_i
D_eff_q_ij     = ( 2 * D_eff_q_i * D_eff_q_j ) / ( D_eff_q_i + D_eff_q_j )
k_diff_q(i, j) = ( D_eff_q_ij * Area_ij / d_ij ) / AV_q(i)     for j in Nbr_i(t)
k_diff_q(i, j) = 0                                             if j is not in Nbr_i(t)

k_vasc_q(i)    = direct capillary blood-to-box exchange rate constant for substance q in box i
                 (1 / time, >= 0; high in well-perfused Set_Nc boxes, low or near 0 in poorly
                 perfused Set_Np boxes; intensive parameter, unchanged on split and averaged on merge)
```

*(Optional dynamic extension: if a substance distributes strictly inside changing fluid/cell spaces between scans, `AV_q(i, t) = VolFluid_i(t) + lam_cell_q * VolCell_i(t) + lam_ecm_q * VolECM_i(t)` may be used; whenever `AV_q(i, t)` changes, always hold `Amt_q(t, i)` fixed and recompute `C_q(t, i) = Amt_q(t, i) / AV_q(i, t)` so zero mass is created or lost.)*

Because `D_eff_q_ij = D_eff_q_ji` and `Area_ij = Area_ji`, diffusion equilibrium (**detailed balance**) holds identically across all neighbor pairs, even where a coarse box borders a finely split box (and similarly for direct blood exchange between `p_body` or box `i` and `c`):

```text
k_diff_q(i, j) * AV_q(i) = D_eff_q_ij * Area_ij / d_ij = k_diff_q(j, i) * AV_q(j)
```

For well-perfused boxes in `Set_Nc` (excluding any box temporarily inside an intratumoral injection set `Set_loc_q` from Step 10):

```text
C_q(t, i)  = C_q(t, c) = C_q(t, c_non)                          for all i in Set_Nc \ Set_loc_q
AV_q(c)    = AV_q(c_non) + Sum over i in Set_Nc \ Set_loc_q of AV_q(i)
Amt_q(t,c) = Amt_q(t, c_non) + Sum over i in Set_Nc \ Set_loc_q of Amt_q(t, i)
k_diff_q(comp1, comp2) = 0                                      if comp1, comp2 in Set_Sc \ Set_loc_q
```

**Optional convective solute transport (interstitial fluid drug drag):**

Using the conservative, non-negative directed fluid fluxes `Q_fl_i_to_j`, `Q_vasc_in_i`, `beta_fl_i * Q_vasc_out_i`, and `Q_lymph_eff_i` from Step 13 (held quasi-static over `[t, t + dt]`), define upwind neighbor convective flux and transvascular/lymphatic convective flux for any box `i`:

```text
Conv_nbr_q(t, i) = rf_q * Sum over j in Nbr_i(t) of [ Q_fl_j_to_i * C_q(t, j) - Q_fl_i_to_j * C_q(t, i) ]

Conv_vl_q(t, i)  = rf_vasc_q * ( Q_vasc_in_i * C_q_blood - beta_fl_i * Q_vasc_out_i * C_q(t, i) )
                 - rf_q * Q_lymph_eff_i * C_q(t, i)
```

where `C_q_blood = C_q(t, c)` for Categories 1 and 2, and `C_q_blood = C_homeo_q` for Category 3. Setting `rf_q = 0` and `rf_vasc_q = 0` disables convective drag for pure diffusion.

**Partition of substances into three transport categories:**

We split `Set_sub = Set_sub_dyn U Set_sub_homeo U Set_sub_endo`:

**Category 1: Dynamic substances (`q in Set_sub_dyn`)**
Includes chemotherapy drugs, active/toxic systemic metabolites, monoclonal antibodies (`anti_PD1`, `anti_CTLA4`, `toci`), cytokines (`IL2`), steroids (`dex`), and vaccine adjuvants (`adj`).

*(Note on bulky protein immunotherapies: Large monoclonal antibodies such as `anti_PD1`, `anti_CTLA4`, and `toci` (~150 kDa) naturally take lower effective tissue diffusivity `D_eff_q_i` and lower convective sieving factors `rf_vasc_q`, `rf_q` than small-molecule chemotherapy drugs, automatically capturing slower antibody penetration into high-pressure tumor cores.)*

The three mass-conserving ODEs for Category 1 substances are:

```text
1) Non-tumor peripheral body (a = p_body):
dAmt_q(t, p_body) / dt =
  - k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  - ( k_decay_q + k_bind_q(p_body) ) * Amt_q(t, p_body)

2) Any tumor or margin box running its own local ODE: a in (Set_Np U Set_loc_q)
   (Set R_q_inj(t, a) = 0 if a is not in Set_loc_q; for any neighbor j in Set_Nc \ Set_loc_q,
    substitute Amt_q(t, j) = C_q(t, c) * AV_q(j) and C_q(t, j) = C_q(t, c)):
dAmt_q(t, a) / dt =
    R_q_inj(t, a)
  + Sum over j in Nbr_a(t) of [ k_diff_q(j, a) * Amt_q(t, j) - k_diff_q(a, j) * Amt_q(t, a) ]
  - k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) )
  - ( k_decay_q + k_bind_q(a) ) * Amt_q(t, a)
  + Conv_nbr_q(t, a)
  + Conv_vl_q(t, a)

3) Central pool c (representing c_non U (Set_Nc \ Set_loc_q), including organ-dependent clearance
   k_elim_q(t) from Step 15, hepatic metabolite inflow MetabIn_q(t) from Step 17, and exact
   opposite capillary, face-diffusion, and convective return across Set_Np U Set_loc_q):
dAmt_q(t, c) / dt =
    R_q_sys(t)
  + MetabIn_q(t)
  - k_elim_q(t) * Amt_q(t, c)
  + k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  + Sum over a in (Set_Np U Set_loc_q) of [ k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) ) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
        [ k_diff_q(a, j) * Amt_q(t, a) - k_diff_q(j, a) * C_q(t, c) * AV_q(j) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      [ rf_q * Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
          ( Q_fl_a_to_j * C_q(t, a) - Q_fl_j_to_a * C_q(t, c) ) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      [ rf_vasc_q * ( beta_fl_a * Q_vasc_out_a * C_q(t, a) - Q_vasc_in_a * C_q(t, c) )
        + rf_q * Q_lymph_eff_a * C_q(t, a) ]
```

*(Note on `k_bind_q(a)`: local cellular binding/consumption in poorly perfused boxes is updated once per discrete time step as a linear function of local cell counts plus a small tissue baseline intercept, and held quasi-static over `[t, t + dt]`. At high concentrations or for receptor-saturating antibodies (target-mediated drug disposition, TMDD), `-k_bind_q(a) * Amt_q(t, a)` is a low-concentration linear approximation of Michaelis-Menten uptake `-Vmax_bind_q(a) * C_q(t, a) / (Km_bind_q + C_q(t, a))`.)*

**Category 2: Homeostatic substances (`q in Set_sub_homeo`)**
Includes oxygen (`O2`), glucose, and baseline blood nutrients maintained at steady arterial levels by the lungs and liver. Do NOT solve a central ODE (otherwise peripheral consumption would artificially drain arterial oxygen). Clamp `Set_Sc`:

```text
C_q(t, comp)   = C_homeo_q                  for all comp in Set_Sc
Amt_q(t, comp) = C_homeo_q * AV_q(comp)     for all comp in Set_Sc
```

For poorly perfused boxes `a in Set_Np`, solve Equation (2) above with `R_q_inj(t, a) = 0`, `k_decay_q = 0`, and `C_q(t, c) = C_homeo_q` as the steady supply boundary.

**Category 3: Endogenous / tumor-produced substances (`q in Set_sub_endo`)**
Includes MMP enzymes (`MMP`), metabolic acid (`acid`), necrotic lysis/SASP signal (`lysis`), and locally activated short-lived prodrug metabolites (Step 17). Clamp systemic blood concentration to baseline `C_homeo_q` (`0` for `MMP` and `lysis`, `> 0` for buffered `acid`), and solve the local ODE across ALL active grid boxes `i in Set_grid_active(t)` (both `Set_Nc` and `Set_Np`):

```text
dAmt_q(t, i) / dt =
    Prod_q(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_homeo_q * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

*(Quasi-static perfusion note: Between clinical MRI/CT scans, the classification `(Set_Nc, Set_Np)`, partition coefficients `K_part_q(i)`, capillary exchange rates `k_vasc_q(i)`, and diffusivities `D_eff_q_i` are held piecewise-constant and recalibrated when new imaging arrives.)*

**3. Intuition**

Splitting tumor boxes into well-perfused (`Set_Nc`) and poorly perfused (`Set_Np`) saves huge computation: boxes right next to working blood vessels immediately match blood drug levels, while diffusion-limited interior boxes evolve locally and form realistic drug and oxygen drop-offs. Splitting substances into three categories prevents two subtle physics bugs: clamping oxygen in blood stops the simulated patient from suffocating, and keeping tumor-secreted molecules in Category 3 stops local enzymes or acid at the tumor rim from being diluted away into the entire body's blood volume. Adding upwind fluid drag captures a key barrier in real solid tumors: high interior fluid pressure pushes bulky drugs like antibodies outward against diffusion.

*[See term-by-term equation intuition ->](#intuition-for-step-9-drug-and-substance-transport-pk)*

**4. Symbol list for Step 9**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `c` | Central blood and well-perfused tumor pool | compartment label |
| `c_non` | Non-tumor central pool | compartment label |
| `p_body` | Non-tumor peripheral body | compartment label |
| `Set_Nc` | Set of well-perfused active grid boxes | subset of `Set_grid_active(t)` |
| `Set_Np` | Set of poorly perfused active grid boxes | subset of `Set_grid_active(t)` |
| `Set_Sc` | Combined central compartment set (`{c, c_non} U Set_Nc`) | finite set |
| `Set_Sp` | Combined peripheral compartment set (`{p_body} U Set_Np`) | finite set |
| `Set_comp` | Set of all PK compartments | finite set |
| `Set_sub_dyn` | Set of Category 1 (dynamic) substances | partition of `Set_sub` |
| `Set_sub_homeo` | Set of Category 2 (homeostatic) substances | partition of `Set_sub` |
| `Set_sub_endo` | Set of Category 3 (tumor-produced) substances | partition of `Set_sub` |
| `Amt_q(t, comp)` | Total amount (moles or mass) of substance `q` in compartment `comp` | `>= 0` |
| `C_q(t, comp)` | Concentration of substance `q` in compartment `comp` (`Amt_q / AV_q`) | `>= 0` |
| `AV_q(comp)` | Apparent volume of distribution of substance `q` in `comp` | volume `> 0` |
| `K_part_q(i)` | Tissue-to-plasma partition coefficient of substance `q` in box `i` | `> 0` |
| `D_eff_q_i` | Effective diffusivity of substance `q` in box `i` | length^2 / time `> 0` |
| `D_eff_q_ij` | Harmonic-mean effective diffusivity of substance `q` across face `(i, j)` | length^2 / time `> 0` |
| `Area_ij` | Shared face area between neighbor boxes `i` and `j` | area `> 0` |
| `d_ij` | Center-to-center distance between neighbor boxes `i` and `j` | length `> 0` |
| `k_diff_q(comp1, comp2)` | First-order shared-face diffusive transfer rate constant (and `p_body <-> c` rate) | `>= 0` (1 / time) |
| `k_vasc_q(i)` | Local capillary blood-to-box exchange rate constant of substance `q` in box `i` | `>= 0` (1 / time) |
| `k_elim_q(t)` | Time-dependent systemic elimination rate of dynamic substance `q` from `c` (Step 15) | `> 0` (1 / time) |
| `k_bind_q(comp)` | Local cellular binding/consumption rate constant of substance `q` | `>= 0` (1 / time) |
| `k_decay_q` | Natural chemical/enzymatic inactivation rate constant of substance `q` | `>= 0` (1 / time) |
| `C_homeo_q` | Clamped physiological blood concentration of Category 2 or Category 3 substance `q` | `>= 0` |
| `Prod_q(t, i)` | Local production/release rate of Category 3 substance `q` inside box `i` | `>= 0` (amount / time) |
| `R_q_sys(t)` | Systemic IV administration rate of substance `q` into blood `c` | `>= 0` (amount / time) |
| `rf_q` | Interstitial tissue convective sieving factor for substance `q` | `[0, 1]` |
| `rf_vasc_q` | Transvascular capillary convective sieving factor for substance `q` | `[0, 1]` |
| `Conv_nbr_q(t, i)` | Upwind neighbor-to-neighbor convective solute flux of `q` into box `i` | amount / time |
| `Conv_vl_q(t, i)` | Upwind transvascular and lymphatic convective solute flux of `q` into box `i` | amount / time |

---

### Step 10: Direct Intratumoral Injection

**1. What this step does**

This step models drugs, immunotherapies, or adjuvants injected directly into the tumor via a needle rather than through a vein, while keeping total injected mass strictly conserved.

**2. The equations**

Split the total administration rate of any Category 1 substance `q` into systemic IV delivery and local intratumoral injection across active boxes:

```text
R_q(t)       = R_q_sys(t) + Sum over i in Set_grid_active(t) of R_q_inj(t, i)
R_q_inj(t, i) = w_inj_q,i * R_q_loc(t)
```

where the depot spread weights satisfy `w_inj_q,i >= 0` and `Sum over i of w_inj_q,i = 1`. For an instantaneous bolus injection of `Dose_q` at time `t0`:

```text
Amt_q(t0+, i) = Amt_q(t0-, i) + w_inj_q,i * Dose_q
```

Define `Set_loc_q` as the set of **local-ODE grids** for substance `q`: every box in the injection depot and its surrounding affected neighbors while `|C_q(t, i) - C_q(t, c)| > tol_loc_q`. On `Set_loc_q`, the uniform-blood shortcut `C_q(t, i) = C_q(t, c)` is suspended even for boxes in `Set_Nc`. Each box `i in Set_loc_q` evolves by its own local ODE using the dynamic central concentration `C_q(t, c)`:

```text
dAmt_q(t, i) / dt =
    R_q_inj(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_q(t, c) * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

For exact mass conservation:
1. Any box `i in (Set_loc_q intersect Set_Nc)` has its apparent volume `AV_q(i)` temporarily subtracted from `AV_q(c)` (and its amount from `Amt_q(t, c)`) upon entering `Set_loc_q`, and added back when `|C_q(t, i) - C_q(t, c)| <= tol_loc_q` and `i` leaves `Set_loc_q`.
2. The exact opposite blood-washout term `+ Sum over i in Set_loc_q of k_vasc_q(i) * (Amt_q(t, i) - C_q(t, c) * AV_q(i))` enters `dAmt_q(t, c) / dt` in Step 9.
3. Any physical liquid volume injected with the drug enters Step 13 as an external fluid inflow `Q_inj_i(t) = w_inj_q,i * R_vol_inj(t)`.

**3. Intuition**

If we injected drug into a well-perfused box (`Set_Nc`) without suspending the uniform-blood shortcut, the model would instantly dilute the needle dose across the whole body's bloodstream. Pulling the depot boxes temporarily into `Set_loc_q` lets a high local drug peak act on the tumor while slowly washing out into the blood, naturally capturing why local injection gives strong tumor kill with much lower systemic side effects (like autoimmune organ damage in Step 15).

*[See term-by-term equation intuition ->](#intuition-for-step-10-direct-intratumoral-injection)*

**4. Symbol list for Step 10**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `R_q(t)` | Total administration rate of `q` | `>= 0` (amount / time) |
| `R_q_loc(t)` | Total local intratumoral injection rate of `q` | `>= 0` (amount / time) |
| `R_q_inj(t, i)` | Rate of substance `q` injected directly into box `i` | `>= 0` (amount / time) |
| `w_inj_q,i` | Spatial depot spread weight of injected substance `q` into box `i` | `[0, 1]`, sums to 1 |
| `Dose_q` | Total amount of substance `q` delivered in an instantaneous local bolus | `>= 0` |
| `Set_loc_q` | Active set of boxes running local ODEs for locally injected substance `q` | subset of `Set_grid_active(t)` |
| `tol_loc_q` | Concentration tolerance for a well-perfused box to exit `Set_loc_q` | `> 0` |
| `R_vol_inj(t)` | Total physical liquid volume injection rate of the needle depot | `>= 0` (volume / time) |

---

### Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance

**1. What this step does**

This step computes the exact physical tissue volume inside each fixed grid box from five mutually exclusive components, models drug-driven cell swelling, tracks mitosis and death water shifts, evolves ECM via MMP enzymes, and tracks macrophage clearance of dead debris.

**2. The equations**

Total physical volume inside fixed box `i` is the sum of five mutually exclusive parts (nothing is counted twice):

```text
V_phys_i(t) = VolCell_i(t) + VolECM_i(t) + VolFluid_i(t) + VolDead_i(t) + VolOther_i(t)
```

**1) Cellular volume (`VolCell_i`) and dynamic swelling/shrinkage**

Includes all integer Markov cells (`Set_live`) PLUS the continuous immune ODE pools (macrophages `Mac_i`, endogenous T cells `E_iA, E_iX`, and CAR-T cells `E_CAR_iA, E_CAR_iX`):

```text
VolCell_i(t) = ( Sum over s in Set_live of [ N_i,s(t) * cellSize_i,s(t) ] )
             + Mac_i(t) * cellSize_Mac
             + ( E_iA(t) + E_iX(t) ) * cellSize_T
             + ( E_CAR_iA(t) + E_CAR_iX(t) ) * cellSize_CAR
```

Each integer cell state's individual volume `cellSize_i,s(t)` adjusts gradually toward a substance-dependent target volume:

```text
cellEffect_i,s(t)     = Sum over q in Set_sub of
                        [ beta_vol_s,q * ( C_q(t, i) / (K_vol_s,q + C_q(t, i)) - C_ref_q / (K_vol_s,q + C_ref_q) ) ]
targetCellSize_i,s(t) = baseCellSize_s * exp( cellEffect_i,s(t) )

cellSize_i,s_raw(t + dt) = cellSize_i,s(t)
                         + ( targetCellSize_i,s(t) - cellSize_i,s(t) ) * ( 1 - exp( -dt / tau_vol_s ) )
```

*(Note: `cellSize_i,s_raw(t + dt)` is checked against available free water in part 3 below before finalizing `cellSize_i,s(t + dt)`.)*

**2) Extracellular matrix (`VolECM_i`) and MMP degradation**

Dry ECM amount `ECMamt_i(t)` is synthesized by live cells (including stromal fibroblasts and cancer cells) and degraded by matrix-degrading enzymes (`q = MMP` in Category 3 PK, `C_homeo_MMP = 0`, decay `k_decay_MMP`):

```text
ECMsynth_i(t)  = Sum over s in Set_live of [ ecmProd_s * N_i,s(t) ]
Prod_MMP(t, i) = ( Sum over s in Set_live of [ p_mmp_s * N_i,s(t) ] ) + p_mmp_Mac * Mac_i(t)

h_MMP(t, i)    = ( C_MMP(t, i)^hill_MMP ) / ( EC50_MMP^hill_MMP + C_MMP(t, i)^hill_MMP )

ECMdegCoeff_i(t) = ( k_deg_0 + k_deg_max * h_MMP(t, i) )
                 * exp( Sum over q in Set_sub with q != MMP of [ beta_deg_q * dh_q(t, i) ] )
```

Holding `ECMsynth_i` and `ECMdegCoeff_i` quasi-static over `[t, t + dt]` yields an exact non-negative exponential update:

```text
If ECMdegCoeff_i(t) > 0:
  ECMamt_i(t + dt) = ECMamt_i(t) * exp( -ECMdegCoeff_i(t) * dt )
                   + ( ECMsynth_i(t) / ECMdegCoeff_i(t) ) * ( 1 - exp( -ECMdegCoeff_i(t) * dt ) )
Else:
  ECMamt_i(t + dt) = ECMamt_i(t) + ECMsynth_i(t) * dt

VolECM_i(t + dt) = ECMamt_i(t + dt) * ECMspecVol_i
```

*(Note: `ECMspecVol_i` is treated as piecewise-constant between clinical scans in this draft, and can later be made dynamic to capture changes in matrix hydration and composition.)*

**3) Interstitial fluid (`VolFluid_i`), mitosis water, and swelling lower-bound cap**

Free interstitial fluid excludes bound water inside `VolECM_i` and evolves as:

```text
VolFluid_i(t + dt) = VolFluid_i(t)
                   + ( netFluidEx_i(t) - cellWaterShift_i(t) - mitosisWaterRate_i(t) + deathWaterRate_i(t) ) * dt
```

Net new cellular volume created by division includes both integer Markov births (`Birth_i,s - DivParent_i,s`) and local continuous T-cell and CAR-T proliferation (`Prolif_T_i`, `Prolif_CAR_i` from Steps 18 and 19):

```text
dV_mitosis_raw_i       = ( Sum over s in Set_live of [ (Birth_i,s(t + dt) - DivParent_i,s(t + dt)) * cellSize_i,s(t) ] )
                       + ( Prolif_T_i(t) * cellSize_T + Prolif_CAR_i(t) * cellSize_CAR ) * dt
dV_mitosis_water_req_i = f_water_div * max(0, dV_mitosis_raw_i)
```

To guarantee `VolFluid_i(t + dt) >= VolFluid_min_i` strictly (never negative):

```text
dV_fluid_pre_i = max( 0, VolFluid_i(t) + ( netFluidEx_i(t) + deathWaterRate_i(t) ) * dt - VolFluid_min_i )

dV_mitosis_water_i    = min( dV_mitosis_water_req_i, dV_fluid_pre_i )
mitosisWaterRate_i(t) = dV_mitosis_water_i / dt

dV_avail_i     = dV_fluid_pre_i - dV_mitosis_water_i
dV_i,s_raw     = cellSize_i,s_raw(t + dt) - cellSize_i,s(t)
dV_swell_req_i = Sum over s in Set_live of [ N_i,s_local(t + dt) * dV_i,s_raw ]
```

If `dV_swell_req_i <= dV_avail_i`, set `cellSize_i,s(t + dt) = cellSize_i,s_raw(t + dt)` for all `s`. Otherwise, scale down ONLY the swelling states (`dV_i,s_raw > 0`):

```text
dV_pos_i      = Sum over s in Set_live with dV_i,s_raw > 0 of [ N_i,s_local(t + dt) * dV_i,s_raw ]
dV_neg_i      = Sum over s in Set_live with dV_i,s_raw < 0 of [ N_i,s_local(t + dt) * (-dV_i,s_raw) ]
alpha_swell_i = min( 1, ( dV_avail_i + dV_neg_i ) / dV_pos_i )

For s with dV_i,s_raw > 0:   cellSize_i,s(t + dt) = cellSize_i,s(t) + alpha_swell_i * dV_i,s_raw
For s with dV_i,s_raw <= 0:  cellSize_i,s(t + dt) = cellSize_i,s_raw(t + dt)
```

Then compute the capped water shift rate:

```text
cellWaterShift_i(t) = ( 1 / dt ) * Sum over s in Set_live of [ N_i,s_local(t + dt) * ( cellSize_i,s(t + dt) - cellSize_i,s(t) ) ]
```

**4) Dead cell debris (`VolDead_i`), water release on death, and macrophage clearance (`Mac_i`)**

When cells die via pathway `mode` (`TrueDeath_i,s`, strictly excluding dividing parents), fraction `gamma_debris(s, mode) in (0, 1]` remains as solid debris (roughly `0.45` to `0.70` for apoptosis, `0.25` to `0.40` for ruptured necrosis) and fraction `1 - gamma_debris(s, mode)` releases intracellular water into `VolFluid_i`:

```text
VolDead_inflow_i(t + dt) = Sum over s in Set_live, mode of
                           [ gamma_debris(s, mode) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]

deathWaterRate_i(t)      = ( 1 / dt ) * Sum over s in Set_live, mode of
                           [ ( 1 - gamma_debris(s, mode) ) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]
```

Check: `VolDead_inflow_i + deathWaterRate_i * dt = Sum over s, mode of TrueDeath_i,s * cellSize_i,s`, conserving total volume identically at the moment of death.

Define local debris volume fraction `phi_dead_i(t) = VolDead_i(t) / V_geom_i`. Continuous active macrophages `Mac_i(t)` (exempt from integer Markov transitions and Binomial migration) enter from blood scaled by bone-marrow output `W_marrow(t) / W_marrow0` (Step 15), increase recruitment in response to debris (and optionally `h_lysis`), and die via natural turnover plus chemotherapy toxicity (explicit 2-way synergy included; set `Add_Mac_int = 0` if not needed):

```text
d_Mac_chemo(C_vec_i(t)) = max( 0, Sum over q in Set_sub of [ Add_Mac_q * h_Mac_q(t, i) ]
                                  + Sum over q < r in Set_sub of [ Add_Mac_int_q,r * h_Mac_q(t, i) * h_Mac_r(t, i) ] )

dMac_i / dt = s_Mac_i * ( W_marrow(t) / W_marrow0 ) * V_geom_i
              * ( 1 + eta_Mac * ( phi_dead_i(t) / (phi_rec_Mac + phi_dead_i(t)) ) + eta_Mac_lys * h_lysis(t, i) )
            - ( d_Mac0 + d_Mac_chemo(C_vec_i(t)) ) * Mac_i(t)
```

Dead debris clears through passive autolysis (`k_auto_i`) plus saturable Michaelis-Menten macrophage phagocytosis (`k_phag_i`, parameterized with `phi_m50 * V_geom_i` so clearance stays invariant under octree splits and merges):

```text
k_phag_i(t)  = ( c_phag * Mac_i(t) ) / ( phi_m50 * V_geom_i + VolDead_i(t) )
k_clear_i(t) = k_auto_i + k_phag_i(t)

VolDead_i(t + dt) = VolDead_i(t) * exp( -k_clear_i(t) * dt ) + VolDead_inflow_i(t + dt)
```

**5) Other acellular space (`VolOther_i`)**

Tracks explicitly modeled non-cellular physical components not counted above (such as blood-vessel lumen volume or acellular deposits). Living endothelial cells belong in `VolCell_i`, never here. If none are modeled separately, set `VolOther_i(t) = 0`.

**3. Intuition**

A tumor does not change size only because cell numbers go up or down. Swelling cells, dense collagen buildup, immune cell flooding (pseudoprogression), and piled-up dead cores all change tumor volume on MRI. Tracking all five components strictly without overlap, drawing swelling and mitosis water from free fluid, and capping swelling so free water never turns negative keeps the tissue physics honest. Making macrophage phagocytosis saturable (`phi_m50`) captures a key real effect: after a massive chemo kill or ablation, macrophages get overwhelmed and dead debris piles up until more arrive or chemo stops suppressing them.

*[See term-by-term equation intuition ->](#intuition-for-step-11-tissue-volume-bookkeeping-cell-swelling-and-debris-clearance)*

**4. Symbol list for Step 11**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `VolCell_i` | Physical volume of live cells (integer Markov cells plus continuous immune pools) in box `i` | volume `>= 0` |
| `VolECM_i` | Physical volume of hydrated extracellular matrix (ECM) in box `i` | volume `>= 0` |
| `VolFluid_i` | Physical volume of free interstitial fluid in box `i` | volume `>= 0` |
| `VolDead_i` | Physical volume of uncleared dead cell debris in box `i` | volume `>= 0` |
| `VolOther_i` | Physical volume of other acellular space (e.g., blood-vessel lumens) in box `i` | volume `>= 0` |
| `cellSize_i,s(t)` | Current average individual volume of state `s` in box `i` | volume `> 0` |
| `baseCellSize_s` | Baseline reference individual volume of state `s` | volume `> 0` |
| `cellSize_Mac` | Average individual physical volume of a macrophage | volume `> 0` |
| `cellSize_T` | Average individual physical volume of an endogenous T cell | volume `> 0` |
| `cellSize_CAR` | Average individual physical volume of a CAR-T cell | volume `> 0` |
| `targetCellSize_i,s` | Drug/environment-dependent target individual volume for state `s` in box `i` | volume `> 0` |
| `cellEffect_i,s` | Log-scale substance effect score on target cell volume for state `s` in box `i` | real number |
| `beta_vol_s,q` | Swelling (`> 0`) or shrinkage (`< 0`) sensitivity of state `s` to substance `q` | real number |
| `K_vol_s,q` | Half-maximal concentration of substance `q` for cell volume effect on state `s` | concentration `> 0` |
| `C_ref_q` | Reference concentration of substance `q` defining `baseCellSize_s` | concentration `>= 0` |
| `tau_vol_s` | Characteristic lag time constant for cell volume adjustment of state `s` | time `> 0` |
| `ECMamt_i` | Dry extracellular matrix (ECM) mass in box `i` | mass `>= 0` |
| `ECMspecVol_i` | Hydrated physical volume per unit dry ECM mass in box `i` | volume / mass `> 0` |
| `ECMsynth_i` | Total dry ECM synthesis rate in box `i` | mass / time `>= 0` |
| `ecmProd_s` | Per-cell dry ECM production rate of state `s` | mass / (cell * time) `>= 0` |
| `ECMdegCoeff_i` | Effective fractional ECM degradation rate in box `i` | `>= 0` (1 / time) |
| `p_mmp_s` | MMP enzyme secretion rate per live cell of state `s` | amount / (cell * time) `>= 0` |
| `p_mmp_Mac` | MMP enzyme secretion rate per active macrophage | amount / (cell * time) `>= 0` |
| `k_deg_0` | Baseline spontaneous ECM degradation rate | `>= 0` (1 / time) |
| `k_deg_max` | Maximum MMP-driven ECM degradation rate | `>= 0` (1 / time) |
| `beta_deg_q` | Modulator sensitivity of ECM degradation to substance `q != MMP` | real number |
| `netFluidEx_i` | Conservative net interstitial fluid exchange rate into box `i` | volume / time |
| `cellWaterShift_i` | Net rate of free interstitial water moving into swelling cells in box `i` | volume / time |
| `mitosisWaterRate_i` | Rate of free interstitial water drawn by newly divided cells in box `i` | volume / time `>= 0` |
| `deathWaterRate_i` | Rate of intracellular water released into free fluid by dying cells in box `i` | volume / time `>= 0` |
| `f_water_div` | Water fraction of newly created divided cell volume drawn from free fluid | `(0, 1]` |
| `VolFluid_min_i` | Minimum non-drainable free interstitial fluid floor in box `i` | volume `>= 0` |
| `alpha_swell_i` | Proportional swelling cap factor keeping `VolFluid_i >= VolFluid_min_i` | `[0, 1]` |
| `gamma_debris(s, mode)` | Retained solid-debris volume fraction on death of state `s` via `mode` | `(0, 1]` |
| `VolDead_inflow_i` | New solid dead-debris volume added to box `i` during the step | volume `>= 0` |
| `Mac_i(t)` | Active macrophage count in box `i` at time `t` | cells `>= 0` |
| `phi_dead_i(t)` | Local dead-debris volume fraction (`VolDead_i / V_geom_i`) | `>= 0` |
| `s_Mac_i` | Baseline macrophage vascular influx rate per unit grid volume in box `i` | cells / (volume * time) `>= 0` |
| `eta_Mac` | Maximum fold-increase in macrophage recruitment from dead debris `phi_dead_i` | `>= 0` |
| `eta_Mac_lys` | Maximum fold-increase in macrophage recruitment from lysis signal `h_lysis` | `>= 0` |
| `phi_rec_Mac` | Half-maximal dead-debris volume fraction for macrophage recruitment | `> 0` |
| `d_Mac0` | Natural macrophage turnover/death rate | `> 0` (1 / time) |
| `d_Mac_chemo` | Local chemotherapy-induced macrophage death rate | `>= 0` (1 / time) |
| `Add_Mac_q` | Single-drug maximum chemo kill rate on macrophages for substance `q` | `>= 0` (1 / time) |
| `Add_Mac_int_q,r` | 2-way chemo interaction parameter for macrophage killing (`q` and `r`) | real number |
| `h_Mac_q` | Macrophage-specific saturating Hill response to substance `q` | `[0, 1]` |
| `c_phag` | Maximum dead-debris volume cleared per macrophage per unit time | volume / (cell * time) `> 0` |
| `phi_m50` | Half-saturation dead-debris volume fraction for macrophage phagocytosis | `> 0` |
| `k_auto_i` | Passive non-macrophage debris autolysis and drainage rate in box `i` | `>= 0` (1 / time) |
| `k_phag_i` | Active saturable macrophage phagocytic clearance rate in box `i` | `>= 0` (1 / time) |
| `k_clear_i` | Total dead-debris clearance rate (`k_auto_i + k_phag_i`) in box `i` | `>= 0` (1 / time) |

---

### Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration

**1. What this step does**

This step converts packed tissue volumes into mechanical contact inhibition (which slows cell-cycle entry and division), computes solid mechanical pressure, and moves integer live cells between neighbor boxes via active crawling and pressure pushing.

**2. The equations**

**a) Local solid packing fraction and mechanical contact inhibition**

All non-fluid components compete for physical space inside fixed box `i`:

```text
phi_solid_i(t) = ( VolCell_i(t) + VolECM_i(t) + VolDead_i(t) + VolOther_i(t) ) / V_geom_i
               = ( V_phys_i(t) - VolFluid_i(t) ) / V_geom_i
```

Let `phi_max_i <= 1 - VolFluid_min_i / V_geom_i` be the physical maximum solid packing fraction (typically `0.80` to `0.85`). The mechanical crowding factor for integer cell state `s` (and for local immune proliferation `phi_crowd_imm_i`) is:

```text
phi_crowd_i(s, t)  = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd(s) )
phi_crowd_imm_i(t) = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd_imm )
```

where `m_crowd(s) > 0` can differ between cancer states (higher `m_crowd`, looser crowding control) and resident healthy states `Set_healthy` (lower `m_crowd` or stricter `phi_max_healthy`, keeping normal tissue quiescent in `G0`). In Step 7, `phi_crowd_i(s, t)` multiplies `G0 -> G1`, `G1 -> S`, and `G2M -> reproduce` hazards.

**b) Solid mechanical pressure (`P_solid_i`)**

When solid packing rises above the stress-free threshold `phi_0` (`0 <= phi_0 < phi_max_i`), compressed cells and ECM generate solid pressure:

```text
P_solid_i(t) = K_solid * max( 0, phi_solid_i(t) - phi_0 )^gamma_p
```

*(Note: `VolECM_i` is treated as an anchored structural scaffold and `VolDead_i` as stationary debris; both raise `P_solid_i`, while pressure advection below pushes live cells.)*

**c) Stochastic inter-grid migration (active crawling + mechanical pushing)**

For each integer live cell state `s in Set_live` in box `i`, define the total out-migration rate to neighbor `j in Nbr_i(t)` as active crawling plus one-way Darcy solid-pressure pushing:

```text
r_mig_ij,s(t) = r_crawl_ij,s(t) + r_push_ij,s(t)

r_crawl_ij,s(t) = ( D_mot_s * Area_ij / ( V_geom_i * d_ij ) ) * Suit_ij,s(t)
Suit_ij,s(t)    = max( 0, 1 - ( phi_solid_j(t) / phi_max_j )^m_mig )
                * exp( -c_ecm_mig_s * phi_ecm_ij(t) )
                * exp( Sum over q in Set_sub of [ chi_mig_s,q * ( h_q(t, j) - h_q(t, i) ) ] )

r_push_ij,s(t)  = ( mu_adv_s * Area_ij / ( V_geom_i * d_ij ) ) * max( 0, P_solid_i(t) - P_solid_j(t) )
```

where `phi_ecm_ij(t) = 0.5 * ( VolECM_i(t) / V_geom_i + VolECM_j(t) / V_geom_j )`.

*(Optional ECM resistance on pushing: In dense fibrotic tumors where stiff collagen also resists bulk mechanical pushing, `mu_adv_s` inside `r_push_ij,s(t)` can be scaled by `exp( -c_ecm_adv * phi_ecm_ij(t) )`, where `c_ecm_adv >= 0` is the matrix pushing-resistance coefficient.)*

Using the same competing-risks survival integral over `[t, t + dt]` (with `R_mig_i,s(u) = Sum over j in Nbr_i(t) of r_mig_ij,s(u)`):

```text
tau_mig_i,s(t) = Integral from u = t to t + dt of R_mig_i,s(u) du
p_mig_i,s(t)   = 1 - exp( -tau_mig_i,s(t) )
p_mig_ij,s(t)  = [ Integral from u = t to t + dt of ( r_mig_ij,s(u) * exp( -Integral from v = t to u of R_mig_i,s(v) dv ) ) du ]
                 / p_mig_i,s(t)
```

Zero-rate guard: If tau_mig_i,s(t) = 0 (equivalently R_mig_i,s(t) = 0), set p_mig_i,s(t) = 0 and F_mig_out_i,s(t) = 0 directly without evaluating p_mig_ij,s(t).

Under the quasi-static simplification (holding `r_mig_ij,s(t)` constant over small `dt`), this simplifies directly to:

```text
p_mig_i,s(t)  = 1 - exp( -R_mig_i,s(t) * dt )
p_mig_ij,s(t) = r_mig_ij,s(t) / R_mig_i,s(t)
```

Draw total migrating cells out of box `i` and split them across neighbors:

```text
F_mig_out_i,s(t) ~ Binomial( N_i,s_local(t + dt), p_mig_i,s(t) )
( F_mig_i_to_j,s(t) : j in Nbr_i(t) ) ~ Multinomial( F_mig_out_i,s(t), ( p_mig_ij,s(t) : j in Nbr_i(t) ) )
```

Update cell counts and compute the exact **volume-conserving count-weighted cell size** so cells moving between boxes carry their physical volume with them:

```text
N_i,s_stay(t + dt) = N_i,s_local(t + dt) - F_mig_out_i,s(t)
N_i,s(t + dt)      = N_i,s_stay(t + dt) + Sum over j in Nbr_i(t) of F_mig_j_to_i,s(t)

If N_i,s(t + dt) > 0:
  cellSize_i,s_final(t + dt) = [ N_i,s_stay(t + dt) * cellSize_i,s(t + dt)
                                 + Sum over j in Nbr_i(t) of ( F_mig_j_to_i,s(t) * cellSize_j,s(t + dt) ) ]
                               / N_i,s(t + dt)
Else:
  cellSize_i,s_final(t + dt) = cellSize_i,s(t + dt)
```

Then set `cellSize_i,s(t + dt) <- cellSize_i,s_final(t + dt)` and recompute `VolCell_i(t + dt)` and `V_phys_i(t + dt)`.

*(Operator-splitting note: Running local Markov transitions before spatial migration assumes `dt` is small enough that a single cell rarely jumps state and crosses a grid face in the same step.)*

**3. Intuition**

Cells move for two different physical reasons. First, some clones actively crawl (`r_crawl`) toward nutrients or away from acid, slowed down by dense collagen fibers (`phi_ecm_ij`) unless MMP enzymes chew a path open. Second, even non-crawling cells get physically shoved outward (`r_push`) when dividing cells overstuff a box and raise solid pressure `P_solid_i`. Setting `phi_0` slightly below normal healthy tissue packing gives healthy tissue a small resting pressure, so when a tumor shrinks after chemo, healthy tissue naturally relaxes inward to fill the space.

*[See term-by-term equation intuition ->](#intuition-for-step-12-mechanical-crowding-solid-pressure-and-cell-migration)*

**4. Symbol list for Step 12**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `phi_solid_i(t)` | Local solid volume fraction `(V_phys_i - VolFluid_i) / V_geom_i` | `>= 0` |
| `phi_max_i` | Maximum physical solid packing fraction in box `i` | `(0, 1]` |
| `phi_crowd_i(s, t)` | Mechanical contact-inhibition crowding factor for integer cell state `s` in box `i` | `[0, 1]` |
| `phi_crowd_imm_i(t)` | Mechanical contact-inhibition crowding factor for local immune proliferation in box `i` | `[0, 1]` |
| `m_crowd(s)` | Crowding steepness exponent for cell-cycle entry and reproduction of state `s` | `> 0` |
| `m_crowd_imm` | Crowding steepness exponent for local immune cell proliferation | `> 0` |
| `m_mig` | Crowding steepness exponent for active cell crawling into neighbor boxes | `> 0` |
| `P_solid_i(t)` | Local solid mechanical compressive pressure in box `i` | pressure `>= 0` |
| `K_solid` | Effective solid tissue elastic stiffness | pressure `> 0` |
| `phi_0` | Stress-free solid packing threshold | `[0, phi_max_i)` |
| `gamma_p` | Nonlinear solid pressure stiffening exponent | `>= 1` |
| `D_mot_s` | Active crawling motility coefficient of integer cell state `s` | length^2 / time `>= 0` |
| `mu_adv_s` | Solid-pressure mechanical pushing mobility of integer cell state `s` | length^2 / (pressure * time) `>= 0` |
| `Suit_ij,s(t)` | Dimensionless neighbor crawling suitability factor from box `i` to neighbor `j` | `>= 0` |
| `c_ecm_mig_s` | Physical ECM hindrance coefficient slowing active crawling of state `s` | `>= 0` |
| `chi_mig_s,q` | Chemotactic crawling sensitivity of state `s` to substance `q` | real number |
| `phi_ecm_ij(t)` | Average ECM volume fraction across shared face `(i, j)` | `>= 0` |
| `r_mig_ij,s` | Total out-migration rate of state `s` from box `i` to neighbor `j` | `>= 0` (1 / time) |
| `r_crawl_ij,s` | Active crawling out-migration rate of state `s` from box `i` to neighbor `j` | `>= 0` (1 / time) |
| `r_push_ij,s` | Solid-pressure pushing out-migration rate of state `s` from box `i` to neighbor `j` | `>= 0` (1 / time) |
| `R_mig_i,s` | Summed out-migration rate of state `s` across all neighbors of box `i` | `>= 0` (1 / time) |
| `tau_mig_i,s` | Integrated out-migration hazard of state `s` out of box `i` over `[t, t + dt]` | `>= 0` |
| `p_mig_i,s` | Total exit probability of a state `s` cell leaving box `i` during `[t, t + dt]` | `[0, 1]` |
| `p_mig_ij,s` | Conditional probability that a migrating state `s` cell moves from box `i` to neighbor `j` | `[0, 1]` |
| `F_mig_out_i,s` | Integer count of state `s` cells leaving box `i` during `[t, t + dt]` | integer `>= 0` |
| `F_mig_i_to_j,s` | Integer count of state `s` cells moving from box `i` to neighbor `j` during `[t, t + dt]` | integer `>= 0` |
| `c_ecm_adv` | Physical ECM pushing-resistance coefficient scaling `mu_adv_s` | `>= 0` |

---

### Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter

**1. What this step does**

This step computes interstitial fluid pressure from total box overfilling, calculates water flow across capillaries, lymphatics, and neighbor faces (Baxter-Jain transport), and applies a symmetric outflow limiter so free fluid never drops below its physical floor.

**2. The equations**

**a) Local interstitial fluid pressure (`P_fluid_i`)**

Fluid pressure responds to total physical volume mismatch relative to fixed box volume `V_geom_i`:

```text
P_fluid_i(t) = P_0 + K_fluid * ( ( V_phys_i(t) / V_geom_i ) - 1 )
```

**b) Raw physical fluid fluxes (Starling, Lymphatic, and Darcy laws)**

```text
Q_vasc_i(t)  = L_vasc_i * V_geom_i * ( P_cap_eff - P_fluid_i(t) )
Q_lymph_i(t) = L_lymph_i * V_geom_i * max( 0, P_fluid_i(t) - P_lymph )

kappa_fl_i(t)  = kappa_fl_0 * exp( -c_perm * phi_solid_i(t) )
kappa_fl_ij(t) = ( 2 * kappa_fl_i(t) * kappa_fl_j(t) ) / ( kappa_fl_i(t) + kappa_fl_j(t) )
```

Split raw fluxes into strictly non-negative inflow and outflow parts:

```text
Q_vasc_in_i  = max( 0,  Q_vasc_i(t) )
Q_vasc_out_i = max( 0, -Q_vasc_i(t) )
Q_raw_i_to_j = kappa_fl_ij(t) * ( Area_ij / d_ij ) * max( 0, P_fluid_i(t) - P_fluid_j(t) )   for j in Nbr_i(t)

Q_out_raw_i  = Q_vasc_out_i + Q_lymph_i(t) + Sum over j in Nbr_i(t) of Q_raw_i_to_j
```

**c) Conservative symmetric outflow flux limiter (`beta_fl_i`)**

Compute how much free water box `i` can safely drain above `VolFluid_min_i`:

```text
V_drain_max_i = max( 0, VolFluid_i(t) - VolFluid_min_i )

If Q_out_raw_i * dt > V_drain_max_i:
  beta_fl_i = V_drain_max_i / ( Q_out_raw_i * dt )
Else:
  beta_fl_i = 1
```

Scale all outgoing fluxes from box `i` by `beta_fl_i` BEFORE summing inflows into neighbors, and add any external intratumoral injection carrier fluid `Q_inj_i(t) >= 0` (from drug depots in Step 10 or CAR-T injections in Step 19):

```text
Q_fl_i_to_j   = beta_fl_i * Q_raw_i_to_j       (used as outflow for i AND exact inflow for j)
Q_vasc_eff_i  = Q_vasc_in_i - beta_fl_i * Q_vasc_out_i
Q_lymph_eff_i = beta_fl_i * Q_lymph_i(t)

netFluidEx_i(t) = Q_vasc_eff_i - Q_lymph_eff_i
                + Sum over j in Nbr_i(t) of ( Q_fl_j_to_i - Q_fl_i_to_j )
                + Q_inj_i(t)
```

**Stability note (octree CFL bound):** Both Darcy fluid flow and solid-pressure advection scale as `Area_ij / (V_geom_i * d_ij)`, which scales as `1 / d_ij^2`. Splitting a box 1-to-8 halves `d_ij` and increases explicit stiffness by 4x. Choose `dt` (or run fluid and advection on sub-steps `dt_sub = dt / n_sub`) satisfying the finest-box CFL bound:

```text
dt_sub << ( d_min^2 ) / max( K_fluid * kappa_fl_max, K_solid * mu_adv_max )
```

**3. Intuition**

Because tumors lack working lymphatic drains (`L_lymph_i` near 0 inside the core), fluid pressure `P_fluid_i` climbs close to capillary blood pressure `P_cap_eff`, driving water outward across the tumor rim and carrying drugs away (Step 9 convective drag). Scaling every outgoing flux by `beta_fl_i` BEFORE adding it to neighbors guarantees two things at once: no box can ever lose more water than it has above `VolFluid_min_i`, and every drop of water leaving box `i` arrives in box `j` with zero leak.

*[See term-by-term equation intuition ->](#intuition-for-step-13-interstitial-fluid-pressure-fluid-exchange-and-flux-limiter)*

**4. Symbol list for Step 13**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `P_fluid_i(t)` | Local interstitial fluid pressure in box `i` | pressure |
| `P_0` | Baseline interstitial fluid pressure | pressure |
| `K_fluid` | Bulk interstitial fluid stiffness | pressure `> 0` |
| `Q_vasc_i` | Raw transvascular filtration rate in box `i` | volume / time |
| `L_vasc_i` | Vascular hydraulic filtration conductance per unit volume | `>= 0` (1 / (pressure * time)) |
| `P_cap_eff` | Effective capillary driving pressure | pressure |
| `Q_lymph_i` | Raw one-way lymphatic drainage rate from box `i` | volume / time `>= 0` |
| `L_lymph_i` | Lymphatic drainage conductance per unit volume | `>= 0` (1 / (pressure * time)) |
| `P_lymph` | Lymphatic one-way valve pressure threshold | pressure |
| `kappa_fl_i` | Local hydraulic fluid permeability in box `i` | length^2 / (pressure * time) `> 0` |
| `kappa_fl_ij` | Harmonic-mean hydraulic permeability across shared face `(i, j)` | length^2 / (pressure * time) `> 0` |
| `kappa_fl_0` | Baseline tissue hydraulic permeability | length^2 / (pressure * time) `> 0` |
| `c_perm` | Sensitivity of hydraulic permeability to solid packing fraction | `>= 0` |
| `Q_vasc_in_i` | Non-negative raw transvascular fluid inflow rate into box `i` | volume / time `>= 0` |
| `Q_vasc_out_i` | Non-negative raw transvascular fluid outflow rate from box `i` | volume / time `>= 0` |
| `Q_raw_i_to_j` | Raw directed Darcy fluid flow rate from box `i` to neighbor `j` | volume / time `>= 0` |
| `Q_out_raw_i` | Total raw outgoing fluid flow rate from box `i` | volume / time `>= 0` |
| `V_drain_max_i` | Maximum drainable free fluid volume above `VolFluid_min_i` | volume `>= 0` |
| `beta_fl_i` | Symmetric outgoing fluid flux limiter factor for box `i` | `[0, 1]` |
| `Q_fl_i_to_j` | Limited directed Darcy fluid flux from box `i` to neighbor `j` | volume / time `>= 0` |
| `Q_vasc_eff_i` | Effective (limited) net transvascular fluid flux into box `i` | volume / time |
| `Q_lymph_eff_i` | Effective (limited) lymphatic fluid drainage rate from box `i` | volume / time `>= 0` |
| `Q_inj_i` | External intratumoral injection carrier liquid volume rate into box `i` | volume / time `>= 0` |
| `d_min` | Smallest active octree box width (side length) | length `> 0` |
| `dt_sub` | Mechanical and fluid sub-step size | time `> 0` |
| `n_sub` | Number of mechanical and fluid sub-steps per outer step `dt` | integer `>= 1` |

---

### Step 14: Adaptive 3D Grid (Octree Split and Merge)

**1. What this step does**

This step dynamically refines spatial resolution (1-to-8 cube splitting) where tissue gradients are steep and coarsens uniform regions (8-to-1 cube merging) to save computation, while strictly conserving integer cell counts, continuous immune pools, tissue volumes, and drug mass.

**2. The equations**

**a) Scale-invariant composite grid dissimilarity (`Dissim_ij` and `Het_i`)**

For any pair of active neighbor boxes `i` and `j in Nbr_i(t)`, define three dimensionless distances in `[0, 1]`:

```text
1) Cell-state composition distance (Total Variation):
   Let p_i,s(t) = N_i,s(t) / N_tot_i(t).
   d_comp_ij(t) = 0.5 * Sum over s in Set_live of | p_i,s(t) - p_j,s(t) |    if N_tot_i > 0 and N_tot_j > 0
   d_comp_ij(t) = 0                                                           if N_tot_i = 0 and N_tot_j = 0
   d_comp_ij(t) = 1                                                           if exactly one of N_tot_i, N_tot_j is 0

2) Physical volume-fraction / packing distance:
   Let phi_cell_i = VolCell_i / V_geom_i, phi_ecm_i = VolECM_i / V_geom_i,
       phi_dead_i = VolDead_i / V_geom_i, phi_fluid_i = VolFluid_i / V_geom_i.
   d_dens_ij(t) = min( 1, 0.5 * ( |phi_cell_i - phi_cell_j| + |phi_ecm_i - phi_ecm_j|
                                  + |phi_dead_i - phi_dead_j| + |phi_fluid_i - phi_fluid_j| ) )

3) Microenvironment / substance distance (via normalized Hill responses):
   d_conc_ij(t) = max over q in Set_sub of [ omega_ref_q * | h_q(t, i) - h_q(t, j) | ]
```

Combine them with non-negative weights summing to 1 (`w_comp + w_dens + w_conc = 1`):

```text
Dissim_ij(t) = w_comp * d_comp_ij(t) + w_dens * d_dens_ij(t) + w_conc * d_conc_ij(t)
Het_i(t)     = max over j in Nbr_i(t) of Dissim_ij(t)
```

**b) 1-to-8 Octree Splitting with slope-limited gradient reconstruction**

Box `i` splits into 8 equal fixed sub-boxes `m = 1, 2, ..., 8` (`V_geom_m = V_geom_i / 8`, centers `x_box_m`) at the end of a step if `V_geom_i > V_min_box` AND any of the following holds:
- `Het_i(t) > Het_split` (steep clone, packing, or substance front), OR
- Box `i` is a coarse healthy-margin box that cancer cells just entered, OR
- Box `i` lies inside an active intratumoral drug depot (`Set_loc_q`) or receives direct CAR-T injection (`R_CAR_inj(t, i) > 0`).
*(Optional 2:1 balance rule: also split any neighbor `j` that would become more than 1 refinement level coarser than child `m`.)*

For any non-negative density or concentration field `u` defined at box centers:
1. Estimate spatial gradient `grad_u_i = (gx, gy, gz)` from face neighbors `j in Nbr_i(t)` via centralintution differences or weighted least squares of `u_j - u_i = dot(grad_u_i, x_box_j - x_box_i)`.
2. Let `u_min = min(u_i, min over j in Nbr_i of u_j)` and `u_max = max(u_i, max over j in Nbr_i of u_j)`.
3. Pick the largest slope limiter `psi_lim_i in [0, 1]` such that all 8 child values satisfy:

```text
u_m = u_i + psi_lim_i * dot( grad_u_i, x_box_m - x_box_i )     (m = 1..8)
max( u_floor, u_min ) <= u_m <= u_max
```

(`u_floor = 0` for cells, ECM, dead debris, and concentrations; `u_floor = VolFluid_min_i / V_geom_i` for interstitial fluid fraction). Because `Sum over m=1..8 of (x_box_m - x_box_i) = 0`, the exact conservation weights sum identically to 1:

```text
If u_i > 0:  w_split_m(u) = u_m / ( 8 * u_i )
If u_i = 0:  w_split_m(u) = 1 / 8
```

Conservative transfer from parent `i` to children `m = 1..8`:

```text
Geometry & Intensive Parameters:
  Split any active intratumoral injection depot weights proportionally across children:
  w_inj_q,m = w_inj_q,i / 8   and   w_CAR_m = w_CAR_i / 8
  (unless the needle track is confined to specific sub-boxes, while keeping Sum_m w_inj_q,m = w_inj_q,i and Sum_m w_CAR_m = w_CAR_i).

  V_geom_m = V_geom_i / 8,   VolFluid_min_m = VolFluid_min_i / 8,   AV_q(m) = AV_q(i) / 8
  Inherit Set_Nc / Set_Np, Set_loc_q membership, K_part_q, k_vasc_q, D_eff_q, L_vasc, L_lymph, s_Mac,
  k_auto, kappa_fl_0, phi_max, k_inf, k_eff, k_inf_CAR, k_eff_CAR.

Integer Cell Counts (exact integer conservation):
  For each s in Set_live with N_i,s > 0:
    ( N_1,s, N_2,s, ..., N_8,s ) ~ Multinomial( N_i,s, ( w_split_1(N_s/V_geom), ..., w_split_8(N_s/V_geom) ) )
    cellSize_m,s = cellSize_i,s

  Lagged True Death Counts (for next step's Prod_lysis and Ag_tot):
  For each s in Set_live and mode with TrueDeath_i,s(t, mode) > 0:
    ( TrueDeath_1,s(t, mode), ..., TrueDeath_8,s(t, mode) ) ~
        Multinomial( TrueDeath_i,s(t, mode), ( w_split_1(TrueDeath/V_geom), ..., w_split_8(TrueDeath/V_geom) ) )

Continuous Immune Pools & Tissue Volumes (exact conservation):
  Mac_m      = w_split_m(Mac / V_geom)      * Mac_i
  E_mA       = w_split_m(E_A / V_geom)      * E_iA          (same for E_mX, E_CAR_mA, E_CAR_mX)
  ECMamt_m   = w_split_m(ECMamt / V_geom)   * ECMamt_i      (inherit ECMspecVol_m = ECMspecVol_i)
  VolFluid_m = w_split_m(VolFluid / V_geom) * VolFluid_i
  VolDead_m  = w_split_m(VolDead / V_geom)  * VolDead_i
  VolOther_m = w_split_m(VolOther / V_geom) * VolOther_i
  Recompute VolCell_m, VolECM_m, V_phys_m.

PK Substance Amounts (exact mass conservation):
  If i in (Set_Nc \ Set_loc_q) and q in (Set_sub_dyn U Set_sub_homeo):
    C_q(t, m)   = C_q(t, c)
    Amt_q(t, m) = C_q(t, c) * AV_q(m)
  Else:
    Reconstruct C_q_m via slope-limited gradient on C_q, and set:
    Amt_q(t, m) = C_q_m * AV_q(m)
    (Under optional dynamic AV_q(m), normalize Amt_q(t, m) = Amt_q(t, i) * [C_q_m * AV_q(m)] / Sum_m'[C_q_m' * AV_q(m')].)
```

Mark parent `i` inactive, activate children `m = 1..8`, and update neighbor lists `Nbr`, `Area`, `d`, `k_diff_q`, `k_bind_q`, and `Prod_q`.

**c) 8-to-1 Octree Merging (coarsening)**

Merging runs AFTER splitting on any complete 8-sibling group `m = 1..8` sharing one parent box `P` if ALL of these hold:
1. All 8 siblings are active leaf boxes and `V_geom_P = Sum_{m=1..8} V_geom_m <= V_max_box`.
2. All 8 siblings share the exact same perfusion class (all in `Set_Nc`, OR all in `Set_Np`).
3. For every locally injected substance `q`, all 8 siblings share the exact same `Set_loc_q` status (all in `Set_loc_q`, OR none in `Set_loc_q`).
4. Every adjacent sibling pair `(m, m')` satisfies `Dissim_mm'(t) < Dissim_merge`, where `Dissim_merge < Het_split` (hysteresis prevents rapid split-merge oscillation).
5. Merging preserves 2:1 neighbor balance (if enabled).

Conservative transfer from siblings `m = 1..8` to parent `P`:

```text
Geometry & Intensive Parameters:
  Sum any active intratumoral injection depot weights across the 8 siblings:
  w_inj_q,P = Sum_{m=1..8} w_inj_q,m   and   w_CAR_P = Sum_{m=1..8} w_CAR_m.

  Omega_P = Union_{m=1..8} Omega_m,   V_geom_P = Sum_{m=1..8} V_geom_m,   VolFluid_min_P = Sum_{m=1..8} VolFluid_min_m
  Inherit common Set_Nc/Set_Np and Set_loc_q status; average intensive parameters across the 8 equal siblings.

Integer Cells & Volume-Conserving Cell Sizes:
  N_P,s(t) = Sum_{m=1..8} N_m,s(t)
  If N_P,s(t) > 0:  cellSize_P,s(t) = [ Sum_{m=1..8} ( N_m,s(t) * cellSize_m,s(t) ) ] / N_P,s(t)
  If N_P,s(t) = 0:  cellSize_P,s(t) = ( 1 / 8 ) * Sum_{m=1..8} cellSize_m,s(t)
  Lagged True Death Counts:
    TrueDeath_P,s(t, mode) = Sum_{m=1..8} TrueDeath_m,s(t, mode)

Continuous Immune Pools & Tissue Volumes:
  Mac_P      = Sum_{m=1..8} Mac_m          (same sum for E_PA, E_PX, E_CAR_PA, E_CAR_PX)
  ECMamt_P   = Sum_{m=1..8} ECMamt_m,      VolECM_P = Sum_{m=1..8} VolECM_m
  If ECMamt_P > 0:  ECMspecVol_P = VolECM_P / ECMamt_P
  Else:             ECMspecVol_P = ( 1 / 8 ) * Sum_{m=1..8} ECMspecVol_m
  VolFluid_P = Sum_{m=1..8} VolFluid_m,    VolDead_P = Sum_{m=1..8} VolDead_m,   VolOther_P = Sum_{m=1..8} VolOther_m
  V_phys_P   = VolCell_P + VolECM_P + VolFluid_P + VolDead_P + VolOther_P

PK Apparent Volumes & Mass-Conserving Concentrations:
  AV_q(P)    = Sum_{m=1..8} AV_q(m)        (effective K_part_q(P) = AV_q(P) / V_geom_P)
  Amt_q(t,P) = Sum_{m=1..8} Amt_q(t, m)
  C_q(t, P)  = Amt_q(t, P) / AV_q(P) = [ Sum_{m=1..8} ( C_q(t, m) * AV_q(m) ) ] / [ Sum_{m=1..8} AV_q(m) ]
```

Mark siblings `m = 1..8` inactive, activate `P`, and update neighbor lists and rates.

**3. Intuition**

An entire 3D human tumor plus healthy margin has huge boring regions (like uniform healthy tissue far from the rim) next to sharp battlefronts (like the invading tumor rim or a drug-penetration cliff). Splitting 1 cube into 8 puts fine detail strictly where gradients are steep, while keeping boring zones coarse. Reconstructing child weights from neighbor slopes avoids boxy stair-stepping, Multinomial splitting keeps cell counts exact integers, and merging only when `Dissim_merge < Het_split` prevents a box from splitting and immediately merging back on the next step.

*[See term-by-term equation intuition ->](#intuition-for-step-14-adaptive-3d-grid-octree-split-and-merge)*

**4. Symbol list for Step 14**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `d_comp_ij` | Cell-state composition (Total Variation) dissimilarity between neighbors `i` and `j` | `[0, 1]` |
| `d_dens_ij` | Physical volume-fraction / packing dissimilarity between neighbors `i` and `j` | `[0, 1]` |
| `d_conc_ij` | Microenvironment / Hill-concentration dissimilarity between neighbors `i` and `j` | `[0, 1]` |
| `Dissim_ij(t)` | Weighted composite dissimilarity between neighbor boxes `i` and `j` | `[0, 1]` |
| `Het_i(t)` | Local maximum heterogeneity score across all face neighbors of box `i` | `[0, 1]` |
| `w_comp` | Dissimilarity weight for cell-state composition (`w_comp + w_dens + w_conc = 1`) | `[0, 1]` |
| `w_dens` | Dissimilarity weight for physical volume-fraction packing (`w_comp + w_dens + w_conc = 1`) | `[0, 1]` |
| `w_conc` | Dissimilarity weight for substance concentrations (`w_comp + w_dens + w_conc = 1`) | `[0, 1]` |
| `omega_ref_q` | Per-substance refinement weight for substance `q` | `[0, 1]` |
| `V_min_box` | Minimum allowed split box volume | volume `> 0` |
| `V_max_box` | Maximum allowed merged box volume | volume `> 0` |
| `Het_split` | Heterogeneity threshold triggering a 1-to-8 octree split | `(0, 1)` |
| `Dissim_merge` | Maximum sibling dissimilarity allowing an 8-to-1 merge (`Dissim_merge < Het_split`) | `(0, 1)` |
| `grad_u_i` | Estimated 3D spatial gradient of field `u` at box center `x_box_i` | vector in `R^3` |
| `psi_lim_i` | Scalar slope limiter for monotone sub-grid reconstruction during a 1-to-8 split | `[0, 1]` |
| `u_floor` | Physical lower-bound floor for reconstructed child density (`0`, or `VolFluid_min_i / V_geom_i` for fluid) | `>= 0` |
| `w_split_m(u)` | Conservative split weight assigned to child `m` (`m = 1..8`) for field `u` | `[0, 1]`, sums to 1 |
| `P` | Merged parent box index formed by an 8-to-1 octree merge | grid index |
| `m` | Child sub-box index during a 1-to-8 split or 8-to-1 merge | `1, 2, ..., 8` |


---

### Step 15: Systemic Organ Toxicity and Clearance Feedback

**1. What this step does**

This step tracks drug and immunotherapy harm to healthy body organs across two categories (fast-renewing tissues and slow/non-dividing organs), and feeds liver and kidney injury back into systemic drug clearance.

**2. The equations**

**a) Fast-renewing healthy tissues: Generalized Friberg stem-cell transit model**

For each fast-renewing healthy tissue or blood lineage `u in {neutrophils, platelets, RBCs, lymphocytes, GI_mucosa, oral_mucosa}`, we track proliferating stem cells `Stem_u(t)`, `m_tr_u` maturation stages `Tr_u,1(t), ..., Tr_u,m_tr_u(t)`, and mature functional cells `W_u(t)`:

```text
E_inhib_u(t) = min( 1, max( 0,
    Sum over q in Set_sub_dyn of [ Emax_in_u,q * h_u,q(C_q(t, comp_u)) ]
  + Sum over q < r in Set_sub_dyn of [ Emax_in_int_u,q,r * h_u,q(C_q(t, comp_u)) * h_u,r(C_r(t, comp_u)) ]
  + E_crs_u * h_CRS_eff(t) ) )

E_kill_u(t)  = max( 0,
    Sum over q in Set_sub_dyn of [ Emax_kl_u,q * h_u,q(C_q(t, comp_u)) ]
  + Sum over q < r in Set_sub_dyn of [ Emax_kl_int_u,q,r * h_u,q(C_q(t, comp_u)) * h_u,r(C_r(t, comp_u)) ] )

dStem_u / dt    = k_tr_u * Stem_u(t) * ( 1 - E_inhib_u(t) ) * ( W_u0 / max(W_u(t), eps_u) )^gamma_u
                - ( k_tr_u + E_kill_u(t) ) * Stem_u(t)

dTr_u,1 / dt    = k_tr_u * ( Stem_u(t) - Tr_u,1(t) )
dTr_u,idx / dt  = k_tr_u * ( Tr_u,(idx-1)(t) - Tr_u,idx(t) )     for idx = 2, 3, ..., m_tr_u
dW_u / dt       = k_tr_u * Tr_u,m_tr_u(t) - k_circ_u * W_u(t)
```

*(Note: Set the 2-way synergy coefficients `Emax_in_int_u,q,r` and `Emax_kl_int_u,q,r` to `0` if drug interactions are not needed for tissue `u`. Set `E_crs_u = 0` for non-marrow tissues like gut mucosa, and positive for bone-marrow lineages to capture CAR-T CRS hematotoxicity.)*

Exact healthy steady state before treatment (`W_u = W_u0`, `E_inhib_u = E_kill_u = 0`):

```text
Stem_u0 = Tr_u,1_0 = ... = Tr_u,m_tr_u_0 = ( k_circ_u / k_tr_u ) * W_u0
```

Mean transit lag through the maturation pipeline is `MTT_u = (m_tr_u + 1) / k_tr_u`. Setting `u = neutrophils`, `m_tr_u = 3`, `k_tr_u = k_circ_u`, and `E_kill_u = 0` recovers the classic 5-compartment Friberg (2002) model.

Safety constraint for schedule optimization, and marrow-health ratio fed into Steps 11 and 18 (`W_marrow` denotes `W_lymphocytes` or `W_neutrophils`):

```text
W_u(t) >= W_u_crit     for all t in [0, T] and all modeled u
```

**b) Slow or non-dividing organs: Cumulative / reversible organ damage (`Dmg_org`)**

For each slow-dividing or non-dividing healthy organ `org in {heart, kidney, liver, nerves, lung, gut, neuro}` (where `neuro` tracks central nervous system toxicity / ICANS), let `C_q(t, comp_org)` be the driving compartment concentration (`comp_org = c` for heart/liver/kidney/lung/neuro, or `p_body` for slow peripheral nerves). Organ damage `Dmg_org(t) >= 0` (scaled so `0` is healthy and `Dmg_org_max = 1` is clinically unacceptable injury) evolves as:

```text
h_org_q(t) = ( C_q(t, comp_org)^hill_org_q ) / ( EC50_org_q^hill_org_q + C_q(t, comp_org)^hill_org_q )

DmgRate_chem_org(t) = max( 0,
    Sum over q in Set_sub_dyn of [ kap_org_q * h_org_q(t) ]
  + Sum over q < r in Set_sub_dyn of [ kap_org_int_q,r * h_org_q(t) * h_org_r(t) ] )

DmgRate_irAE_org(t) = kap_irAE_org * ( E_c(t) / E_c0 )
                    * ( c_ctla_org * h_CTLA4(t, c) + c_pd1_org * h_PD1(t, c)
                        + c_dual_org * h_CTLA4(t, c) * h_PD1(t, c) )
                    * ( 1 - eta_dex_irAE * h_dex(t, c) )

DmgRate_off_org(t)  = kap_off_org * alpha_CAR_org * ( E_CAR_c(t) / (K_off_org + E_CAR_c(t)) )

DmgRate_crs_org(t)  = kap_crs_org * h_CRS_eff(t)
                    * ( 1 + c_car_bbb_org * ( E_CAR_c(t) / (K_bbb_org + E_CAR_c(t)) ) )

dDmg_org / dt = DmgRate_chem_org(t) + DmgRate_irAE_org(t) + DmgRate_off_org(t) + DmgRate_crs_org(t)
              - k_rep_org * Dmg_org(t)
```

*(Note: Set `kap_org_int_q,r = 0` if two-drug organ toxicity synergy is not needed. Set `k_rep_org = 0` for purely irreversible cumulative injury like lifetime anthracycline heart toxicity. Set `c_car_bbb_org = 0` for non-CNS organs. For linear low-concentration cumulative AUC injury, `h_org_q(t)` may be replaced by `C_q(t, comp_org)`.)*

Safety constraint for schedule optimization:

```text
Dmg_org(t) <= Dmg_org_max     for all t in [0, T] and all modeled organs org
```

**c) Organ-to-PK clearance feedback**

Liver and kidney damage directly slow down central elimination `k_elim_q(t)` of Category 1 dynamic drugs and active metabolites in Step 9 (evaluated quasi-statically at the start of `[t, t + dt]`):

```text
k_elim_q(t) = max( k_elim_q_min,
                   k_elim_q0 * ( 1 - psi_liver_q * (Dmg_liver(t) / Dmg_liver_max)
                                   - psi_kidney_q * (Dmg_kidney(t) / Dmg_kidney_max) ) )
```

with `psi_liver_q >= 0`, `psi_kidney_q >= 0`, and `psi_liver_q + psi_kidney_q <= 1`. For large protein immunotherapies cleared by cellular catabolism (`anti_PD1`, `anti_CTLA4`, `toci`), set `psi_liver_q = psi_kidney_q = 0`.

**3. Intuition**

Local healthy cells inside the tumor are rarely the real reason doctors stop chemotherapy. The real dose limits are body-wide organ toxicities: bone marrow collapse (white blood cells hitting bottom 1 to 2 weeks after a dose), autoimmune organ inflammation (`irAE`) from checkpoint inhibitors, on-target off-tumor CAR-T attack on organs that weakly express the target marker, CRS brain stress (`ICANS`), and liver or kidney injury. Feeding `Dmg_liver` and `Dmg_kidney` back into `k_elim_q(t)` captures a dangerous real-world spiral: overdosing injures clearance organs, which slows drug removal, which makes blood drug levels stay higher for longer and causes even more injury.

*[See term-by-term equation intuition ->](#intuition-for-step-15-systemic-organ-toxicity-and-clearance-feedback)*

**4. Symbol list for Step 15**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `u` | Fast-renewing healthy tissue or blood lineage index | tissue label |
| `comp_u` | Driving PK compartment (`c` or `p_body`) for fast-renewing tissue `u` | compartment label |
| `Stem_u(t)` | Proliferating stem cells of tissue `u` | concentration or count `>= 0` |
| `Tr_u,idx(t)` | Maturation transit stage `idx` (`1..m_tr_u`) of tissue `u` | concentration or count `>= 0` |
| `W_u(t)` | Mature functional cells of tissue `u` | concentration or count `>= 0` |
| `W_u0` | Baseline healthy level of mature functional cells `W_u` | concentration or count `> 0` |
| `W_u_crit` | Clinical minimum safety floor for mature functional cells `W_u` | concentration or count `> 0` |
| `W_marrow(t)` | Bone-marrow proxy count (`W_lymphocytes` or `W_neutrophils`) | concentration or count `>= 0` |
| `W_marrow0` | Baseline healthy bone-marrow proxy count | concentration or count `> 0` |
| `k_tr_u` | Stem-cell maturation transit rate constant | `> 0` (1 / time) |
| `k_circ_u` | Mature functional cell clearance rate constant | `> 0` (1 / time) |
| `gamma_u` | Homeostatic rebound exponent | `> 0` |
| `eps_u` | Positive zero-division floor for `W_u(t)` | `> 0` |
| `m_tr_u` | Number of maturation transit stages in tissue `u` | integer `>= 1` |
| `E_inhib_u` | Fractional stem-cell division inhibition in tissue `u` | `[0, 1]` |
| `E_kill_u` | Direct cytotoxic stem-cell kill rate in tissue `u` | `>= 0` (1 / time) |
| `E_crs_u` | CRS bone-marrow suppression weight on tissue `u` | `[0, 1]` |
| `Emax_in_u,q` | Single-drug maximum stem-cell inhibition weight of substance `q` on tissue `u` | `[0, 1]` |
| `Emax_in_int_u,q,r` | 2-way drug interaction coefficient for stem-cell inhibition between `q` and `r` | real number |
| `Emax_kl_u,q` | Single-drug maximum direct stem-cell kill rate of substance `q` on tissue `u` | `>= 0` (1 / time) |
| `Emax_kl_int_u,q,r` | 2-way drug interaction coefficient for direct stem-cell killing between `q` and `r` | real number (1 / time) |
| `h_u,q` | Tissue-specific Hill response of substance `q` on tissue `u` | `[0, 1]` |
| `org` | Slow or non-dividing healthy organ index | organ label |
| `comp_org` | Driving PK compartment (`c` or `p_body`) for slow organ `org` | compartment label |
| `Dmg_org(t)` | Current functional damage index of slow organ `org` | `>= 0` |
| `Dmg_org_max` | Clinical unacceptable injury ceiling for slow organ `org` | `> 0` |
| `h_org_q` | Organ-specific Hill response of substance `q` on organ `org` | `[0, 1]` |
| `EC50_org_q` | Half-maximal injury concentration of substance `q` for organ `org` | concentration `> 0` |
| `hill_org_q` | Hill steepness exponent of substance `q` for organ `org` | `> 0` |
| `kap_org_q` | Single-drug maximum chemical injury rate of substance `q` on organ `org` | `>= 0` (1 / time) |
| `kap_org_int_q,r` | 2-way drug interaction coefficient for chemical injury between `q` and `r` | real number (1 / time) |
| `k_rep_org` | Natural repair rate of slow organ `org` | `>= 0` (1 / time) |
| `kap_irAE_org` | Autoimmune irAE injury rate coefficient for organ `org` | `>= 0` (1 / time) |
| `c_ctla_org` | Single-agent anti-CTLA-4 autoimmune irAE weight on organ `org` | `>= 0` |
| `c_pd1_org` | Single-agent anti-PD-1/PD-L1 autoimmune irAE weight on organ `org` | `>= 0` |
| `c_dual_org` | Dual anti-CTLA-4 + anti-PD-1 synergy weight for autoimmune irAE on organ `org` | `>= 0` |
| `eta_dex_irAE` | Corticosteroid (`dex`) suppression efficiency against autoimmune irAEs | `[0, 1]` |
| `kap_off_org` | CAR-T on-target, off-tumor injury rate coefficient for organ `org` | `>= 0` (1 / time) |
| `alpha_CAR_org` | Healthy organ `org` expression level of the CAR target antigen | `[0, 1]` |
| `K_off_org` | Half-maximal circulating CAR-T pool for off-tumor injury on organ `org` | cells `> 0` |
| `kap_crs_org` | CRS organ injury rate coefficient for organ `org` | `>= 0` (1 / time) |
| `c_car_bbb_org` | CAR-T blood-brain barrier amplification factor for CNS injury | `>= 0` |
| `K_bbb_org` | Half-maximal circulating CAR-T pool for blood-brain barrier amplification | cells `> 0` |
| `k_elim_q0` | Healthy baseline central elimination rate of dynamic substance `q` | `> 0` (1 / time) |
| `k_elim_q_min` | Strict positive lower floor on central elimination rate of substance `q` | `> 0` (1 / time) |
| `psi_liver_q` | Hepatic elimination sensitivity fraction for dynamic substance `q` | `[0, 1]` |
| `psi_kidney_q` | Renal elimination sensitivity fraction for dynamic substance `q` | `[0, 1]` |

---

### Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs

**1. What this step does**

This step models the systemic inflammatory cytokine storm (CRS) triggered by CAR-T engagement and macrophage amplification (or high-dose IL-2), along with corticosteroid and tocilizumab rescue drugs.

**2. The equations**

**a) Global CAR-T target engagement and macrophage amplification signal**

Using local active CAR-T cells `E_CAR_iA(t)`, CAR-target tumor burden `N_CAR_pos_i(t)` (Step 19), and active macrophages `Mac_i(t)` (Step 11), define the octree-invariant global engagement signal:

```text
Eng_CAR_tot(t) = Sum over i in Set_grid_active(t) of
                 [ E_CAR_iA(t) * ( N_CAR_pos_i(t) / (K_eng * V_geom_i + N_CAR_pos_i(t)) )
                   * ( 1 + b_mac_crs * ( Mac_i(t) / (K_mac_crs * V_geom_i + Mac_i(t)) ) ) ]
```

**b) Systemic CRS cytokine ODE (`C_CRS`)**

Lumped systemic inflammatory cytokine concentration `C_CRS(t, c)` (representing IL-6 / IFN-gamma storm activity) evolves in blood `c` as:

```text
dC_CRS(t, c) / dt = ( 1 - eta_dex_crs * h_dex(t, c) )
                  * ( sigma_CRS * Eng_CAR_tot(t)
                      + sigma_CRS_off * E_CAR_c(t) * ( Sum over org of alpha_CAR_org )
                      + sigma_CRS_IL2 * h_IL2(t, c) * E_c(t) )
                  - k_clear_CRS * C_CRS(t, c)
```

**c) Tocilizumab rescue blockade and safety constraint**

Tocilizumab (`q = toci` in Category 1 PK) blocks IL-6 receptors on host tissues without stopping CAR-T cells from killing tumor cells. Effective tissue-damaging CRS level and its Hill signal (used in Step 15a and 15b) are:

```text
C_CRS_eff(t, c) = C_CRS(t, c) * ( 1 - eta_toci * h_toci(t, c) )
h_CRS_eff(t)    = ( C_CRS_eff(t, c)^hill_crs ) / ( EC50_crs^hill_crs + C_CRS_eff(t, c)^hill_crs )
```

Optimization safety constraint:

```text
C_CRS_eff(t, c) <= C_CRS_max     for all t in [0, T]
```

**3. Intuition**

When many CAR-T cells bind tumor targets at once, they activate nearby macrophages (`Mac_i`), which flood the bloodstream with inflammatory cytokines. Multiplying `K_eng` and `K_mac_crs` by `V_geom_i` keeps this signal completely unchanged if grid boxes split or merge. Steroids (`dex`) turn down cytokine production directly (at the cost of also slowing down T cells and CAR-T cells in Steps 18 and 19), while tocilizumab (`toci`) shields host organs from the storm without weakening tumor kill.

*[See term-by-term equation intuition ->](#intuition-for-step-16-cytokine-release-syndrome-crs-and-rescue-drugs)*

**4. Symbol list for Step 16**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `Eng_CAR_tot(t)` | Global macrophage-amplified CAR-T target engagement signal | `>= 0` (cells) |
| `K_eng` | Half-maximal CAR-target cancer cell density for engagement | cells / vol `> 0` |
| `K_mac_crs` | Half-maximal macrophage density for CRS amplification | cells / vol `> 0` |
| `b_mac_crs` | Macrophage IL-6 amplification factor for CRS | `>= 0` |
| `C_CRS(t, c)` | Raw blood CRS cytokine concentration | concentration `>= 0` |
| `C_CRS_eff(t, c)` | Tocilizumab-blocked effective CRS cytokine level | concentration `>= 0` |
| `C_CRS_max` | Clinical safety ceiling on effective CRS level | concentration `> 0` |
| `h_CRS_eff(t)` | Effective CRS Hill severity signal | `[0, 1]` |
| `EC50_crs` | Half-maximal CRS severity concentration | concentration `> 0` |
| `hill_crs` | Hill steepness exponent for CRS severity | `> 0` |
| `sigma_CRS` | CRS cytokine release rate from tumor CAR-T engagement | conc / (cell*time) `>= 0` |
| `sigma_CRS_off` | CRS cytokine release rate from off-tumor CAR-T engagement | conc / (cell*time) `>= 0` |
| `sigma_CRS_IL2` | CRS cytokine release rate from high-dose IL-2 activation | conc / (cell*time) `>= 0` |
| `k_clear_CRS` | Natural blood CRS cytokine clearance rate | `> 0` (1 / time) |
| `eta_dex_crs` | Steroid (`dex`) suppression efficiency on CRS production | `[0, 1]` |
| `eta_toci` | Tocilizumab (`toci`) IL-6R blockade efficiency against CRS | `[0, 1]` |

---

### Step 17: Active Drug Metabolites and Cellular Byproducts

**1. What this step does**

This step couples active or toxic drug metabolites to parent drug conversion, and defines two lumped endogenous cellular byproduct fields (metabolic acid and necrotic lysis/SASP) inside the Category 3 PK transport layer. Chemically inactive waste is ignored because elimination rates already account for it.

**2. The equations**

**a) Active and toxic drug metabolites**

*Case 1: Systemic (liver/central) parent-to-metabolite cascade (Category 1)*

For any active or toxic systemic metabolite `q in Set_sub_dyn` (such as SN-38 from irinotecan, or cardiotoxic doxorubicinol), its metabolic production source term entering `dAmt_q(t, c) / dt` in Step 9 is:

```text
MetabIn_q(t) = Sum over r in Set_sub_dyn of [ frac_met(r -> q) * k_elim_r(t) * Amt_r(t, c) ]
```

with conservation constraint `Sum over q of frac_met(r -> q) <= 1` (assuming molar units; in mass units multiply by molecular weight ratio `MW_q / MW_r`). For protein immunotherapies (which break down into ordinary amino acids), set `frac_met(r -> q) = 0`. *(At very high doses where liver enzymes saturate, linear conversion may be replaced by a saturable Michaelis-Menten rate. In addition, if a parent drug splits heavily between liver metabolism and kidney excretion, `k_elim_r(t)` can be split into `k_elim_liver_r(t) + k_elim_kidney_r(t) + k_elim_other_r` so liver injury `Dmg_liver(t)` specifically scales hepatic metabolite creation.)*

*Case 2: Local tumor-activated prodrugs (Category 3)*

For prodrugs activated locally inside tumor tissue (such as hypoxia-activated prodrugs), track short-lived active metabolite `q in Set_sub_endo` (`C_homeo_q = 0`) with local production rate in box `i`:

```text
Prod_q(t, i) = Sum over r in Set_sub_dyn of [ frac_loc(r -> q, h_O2(t, i)) * k_act_r(i) * Amt_r(t, i) ]
```

where `k_act_r(i) <= k_bind_r(i)` is the local activation rate constant and `frac_loc(r -> q, h_O2)` is in `[0, 1]` (for a hypoxia-activated prodrug, `frac_loc = frac_max(r -> q) * (1 - h_O2(t, i))`). *(If a locally activated metabolite survives long enough in blood to cause systemic toxicity, track it in Category 1 with washout return into `c`, matching Step 10.)*

**b) Metabolic acidosis field (`q = acid`, Category 3)**

Tracked across all active boxes via Step 9's Category 3 ODE with buffered blood baseline `C_homeo_acid > 0`, `k_decay_acid = 0`, and `k_bind_acid(i) = 0`. Local production increases under hypoxia (Pasteur effect) on top of aerobic glycolysis (Warburg effect):

```text
Prod_acid(t, i) = Sum over s in Set_live of
                  [ p_acid_s * ( 1 + g_hyp_acid_s * ( 1 - h_O2(t, i) ) ) * N_i,s(t) ]
```

Its Hill signal `h_acid(t, i)` feeds into ECM degradation (`beta_deg_acid`, Step 11), PD hazards (Step 7, including normal-cell harm and weak-base drug neutralization via 2-way interactions), and T-cell / CAR-T exhaustion (Steps 18 and 19).

**c) Necrotic lysis and senescence SASP field (`q = lysis`, Category 3)**

Tracked across all active boxes via Step 9's Category 3 ODE with `C_homeo_lysis = 0` and natural breakdown `k_decay_lysis > 0`. Using true death counts from the most recently completed Markov step `[t - dt, t]` (avoiding circularity) plus continuous SASP secretion from senescent cells `Set_sen`:

```text
Prod_lysis(t, i) = ( 1 / dt ) * Sum over s in Set_live, mode of
                     [ sigma_lysis(mode) * TrueDeath_i,s(t, mode) * cellSize_i,s(t) ]
                 + Sum over s in Set_sen of [ sigma_sasp_s * N_i,s(t) ]
```

where `sigma_lysis(necrosis) >> sigma_lysis(apoptosis)` because necrotic cells burst open while apoptotic cells stay neatly packaged. Its Hill signal `h_lysis(t, i)` feeds into PD bystander toxicity and SASP effects (Step 7), macrophage recruitment (Step 11), and T-cell / CAR-T infiltration and chemotaxis (Steps 18 and 19).

**3. Intuition**

Modeling hundreds of individual chemical byproducts separately would make the model impossible to fit. Lumping cellular secretions into just two functional Category 3 fields (`acid` and `lysis`) captures the big biological effects cleanly: hypoxic cores turn acidic (suppressing T cells and chewing ECM) and dying necrotic cells spill alarms and toxins (causing bystander harm and pulling immune cells in). Because both fields reuse the Category 3 PK transport ODE, they automatically inherit diffusion, blood buffering, fluid drag, and exact octree split/merge conservation.

*[See term-by-term equation intuition ->](#intuition-for-step-17-active-drug-metabolites-and-cellular-byproducts)*

**4. Symbol list for Step 17**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `MetabIn_q(t)` | Systemic metabolic production rate of active/toxic metabolite `q` in blood `c` | `>= 0` (amount / time) |
| `frac_met(r -> q)` | Fraction of eliminated parent drug `r` converted into metabolite `q` | `[0, 1]`, sum over `q` `<= 1` |
| `frac_loc(r -> q, h_O2)` | Local prodrug conversion fraction (function of oxygen) | `[0, 1]` |
| `k_act_r(i)` | Local prodrug activation rate constant in box `i` | `>= 0` (1 / time) |
| `p_acid_s` | Baseline aerobic acid secretion rate per cell `s` | `>= 0` (amount / (cell*time)) |
| `g_hyp_acid_s` | Hypoxic glycolysis boost factor for cell state `s` | `>= 0` |
| `sigma_lysis(mode)` | Lysis/DAMP signal release intensity per unit lysed cell volume for death pathway `mode` | `>= 0` (amount / volume) |
| `sigma_sasp_s` | Continuous SASP signal secretion rate per senescent cell `s in Set_sen` | `>= 0` (amount / (cell*time)) |

---

### Step 18: Endogenous Adaptive Immune System (T Cells)

**1. What this step does**

This step models the patient's natural adaptive T-cell response across two scales: systemic priming and expansion in blood/lymph nodes, and local active versus exhausted T-cell pools inside each 3D box that kill matching tumor clones.

**2. The equations**

All adaptive T-cell pools are continuous ODE variables EXEMPT from integer Markov transitions (no double-counting or double-killing), while contributing physically to `VolCell_i(t)` in Step 11.

**a) Global antigen presentation (`Ag_tot`) and systemic T-cell pool (`E_c`)**

Using true cancer cell deaths from the most recently completed Markov step `[t - dt, t]`:

```text
Ag_tot(t) = Ag_vac_sys(t)
          + ( 1 / dt ) * Sum over i in Set_grid_active(t) of
            [ ( 1 + b_apc * ( Mac_i(t) / (K_apc * V_geom_i + Mac_i(t)) ) + b_adj * h_adj(t, i) )
              * Sum over s in Set_cancer, mode of ( alpha_imm(clone(s)) * w_imm(mode) * TrueDeath_i,s(t, mode) ) ]
```

Define the shared systemic lymphocyte carrying-capacity factor `f_niche(t)` (shared with circulating CAR-T cells from Step 19), the immunotherapy-modulated priming rate `rho_prime_eff(t)`, and chemo-induced T-cell lymphodepletion `d_E_chemo` (with explicit 2-way synergy; set `Add_E_int = 0` if not needed):

```text
L_total_c(t) = E_c(t) + E_CAR_c(t) + E_CAR_mem(t)
f_niche(t)   = max( 0, 1 - L_total_c(t) / L_niche_max )

rho_prime_eff(t) = rho_prime_0 * ( 1 + g_CTLA4 * h_CTLA4(t, c) + g_IL2_c * h_IL2(t, c) )
                 * ( 1 - eta_dex_T * h_dex(t, c) )

d_E_chemo(C_vec(t, comp)) = max( 0,
    Sum over q in Set_sub_dyn of [ Add_E_q * h_E_q(t, comp) ]
  + Sum over q < r in Set_sub_dyn of [ Add_E_int_q,r * h_E_q(t, comp) * h_E_r(t, comp) ] )

dE_c / dt = s_E * ( W_marrow(t) / W_marrow0 )
          + rho_prime_eff(t) * E_c(t) * ( Ag_tot(t) / (K_ag + Ag_tot(t)) ) * f_niche(t)
          - ( d_E0 + d_E_chemo(C_vec(t, c)) ) * E_c(t)
          - Sum over i in Set_grid_active(t) of Influx_T_i(t)
          + Sum over i in Set_grid_active(t) of Efflux_T_i(t)
```

*(Large-reservoir simplification: if tumor T-cell uptake is tiny compared to the whole-body lymphoid pool, the `- Sum Influx_T_i + Sum Efflux_T_i` terms may be dropped from `dE_c / dt`.)*

**b) Local voxel active (`E_iA`) and exhausted (`E_iX`) T cells**

Blood-to-tissue entry, exit, local checkpoint exhaustion, reinvigoration, and IL-2-driven proliferation in fixed box `i`:

```text
Influx_T_i(t) = k_inf_i * V_geom_i * exp( -c_ecm_T * phi_ecm_i(t) ) * ( 1 + eta_T * h_lysis(t, i) ) * E_c(t)
Efflux_T_i(t) = k_eff_i * E_iA(t)

phi_evade_i(t) = [ Sum over clone in Set_clones of ( p_evade(clone) * N_i,clone(t) ) ]
                 / ( N_cancer_i(t) + eps_T * V_geom_i )

mu_exh_i(t) = ( mu_exh_0 + mu_tumor_exh * phi_evade_i(t)
                * ( 1 - eta_PD1 * h_PD1(t, i) ) * ( 1 - eta_CTLA4_loc * h_CTLA4(t, i) ) )
            * ( 1 + c_hyp_exh * ( 1 - h_O2(t, i) ) + c_acid_exh * h_add_acid(t, i) )

mu_rec_i(t) = mu_rec_0 * ( 1 + g_rec_PD1 * h_PD1(t, i) + g_rec_IL2 * h_IL2(t, i) )

Prolif_T_i(t) = rho_T_loc * h_IL2(t, i) * phi_crowd_imm_i(t) * ( 1 - eta_dex_T * h_dex(t, i) ) * E_iA(t)
```

Optional conservative neighbor-to-neighbor T-cell migration and chemotaxis (`T_nbr_flux_iA`, `T_nbr_flux_iX`; set `D_T = D_TX = 0` if blood infiltration dominates):

```text
J_TA_i_to_j(t) = D_T * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) )
               * exp( chi_T * ( h_lysis(t, j) - h_lysis(t, i) ) ) * ( E_iA(t) / V_geom_i )

J_TX_i_to_j(t) = D_TX * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) ) * ( E_iX(t) / V_geom_i )

T_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_TA_j_to_i(t) - J_TA_i_to_j(t) )
T_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_TX_j_to_i(t) - J_TX_i_to_j(t) )
```

Local T-cell ODEs:

```text
dE_iA / dt = Influx_T_i(t) - Efflux_T_i(t) + Prolif_T_i(t)
           - mu_exh_i(t) * E_iA(t) + mu_rec_i(t) * E_iX(t)
           - ( d_E_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iA(t)
           + T_nbr_flux_iA(t)

dE_iX / dt = mu_exh_i(t) * E_iA(t) - mu_rec_i(t) * E_iX(t)
           - ( d_EX_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iX(t)
           + T_nbr_flux_iX(t)
```

**c) Ratio-dependent T-cell killing hazard (plugs into Step 7)**

For any live cancer state `s in Set_cancer` belonging to `clone(s)` in box `i` (and `0` for resident healthy states `s in Set_healthy` since `alpha_imm = 0`):

```text
r_imm_i(t) = E_iA(t) / ( N_cancer_i(t) + eps_T * V_geom_i )
h_imm(t, i) = ( r_imm_i(t)^p_imm ) / ( r_imm_i(t)^p_imm + r50_imm^p_imm )

haz_death_Tcell_i(s, t) = A_imm * alpha_imm(clone(s))
                        * ( 1 - b_evade * p_evade(clone(s)) * ( 1 - eta_PD1 * h_PD1(t, i) ) )
                        * h_imm(t, i)
```

**3. Intuition**

The adaptive immune system works like a feedback loop. When immunogenic tumor cells die (especially via necrosis, ablation, or radiation), macrophages present their antigens and expand the systemic hunter pool `E_c`. Those T cells try to enter tumor boxes, get slowed by thick collagen (`c_ecm_T`), get pulled in by lysis alarms (`eta_T`), and get worn down by tumor checkpoints, low oxygen, and acid (`mu_exh_i`). Checkpoint inhibitors (`anti_PD1`, `anti_CTLA4`) remove those brakes. Meanwhile, cancer clones that mutate toward lower `alpha_imm` or higher `p_evade` survive better, producing natural immune escape (immunoediting).

*[See term-by-term equation intuition ->](#intuition-for-step-18-endogenous-adaptive-immune-system-t-cells)*

**4. Symbol list for Step 18**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `E_c(t)` | Systemic tumor-reactive T-cell pool in blood/lymphoid space | cells `>= 0` |
| `E_c0` | Healthy baseline systemic tumor-reactive T-cell pool | cells `> 0` |
| `E_iA(t)` | Local active endogenous T-cell count in box `i` | cells `>= 0` |
| `E_iX(t)` | Local exhausted endogenous T-cell count in box `i` | cells `>= 0` |
| `Ag_tot(t)` | Global antigen presentation rate driving systemic T-cell priming | antigen-cells / time `>= 0` |
| `Ag_vac_sys(t)` | External systemic cancer vaccine priming signal | antigen-cells / time `>= 0` |
| `alpha_imm(clone)` | Clone immune visibility / antigenicity (`0` for `Set_healthy`) | `>= 0` |
| `w_imm(mode)` | Immunogenicity weight of death pathway `mode` | `>= 0` |
| `b_apc` | Maximum macrophage antigen-presentation fold-boost | `>= 0` |
| `K_apc` | Half-maximal macrophage density for antigen-presentation boost | cells / volume `> 0` |
| `b_adj` | Intratumoral vaccine adjuvant fold-boost to local antigen presentation | `>= 0` |
| `L_total_c(t)` | Total circulating T plus CAR-T lymphocyte pool | cells `>= 0` |
| `L_niche_max` | Shared systemic lymphoid carrying capacity | cells `> 0` |
| `f_niche(t)` | Shared systemic homeostatic niche factor | `[0, 1]` |
| `s_E` | Baseline systemic T-cell production/influx rate | cells / time `>= 0` |
| `rho_prime_0` | Baseline systemic antigen-driven T-cell priming rate | `>= 0` (1 / time) |
| `rho_prime_eff(t)` | Immunotherapy-modulated effective T-cell priming rate | `>= 0` (1 / time) |
| `K_ag` | Half-maximal global antigen presentation rate for priming saturation | antigen-cells / time `> 0` |
| `g_CTLA4` | Systemic anti-CTLA-4 priming expansion boost | `>= 0` |
| `g_IL2_c` | Systemic IL-2 priming expansion boost | `>= 0` |
| `eta_dex_T` | Corticosteroid (`dex`) suppression of T-cell proliferation | `[0, 1]` |
| `d_E0` | Natural turnover/death rate of systemic T cells `E_c` | `> 0` (1 / time) |
| `d_E_loc0` | Natural turnover/death rate of local active T cells `E_iA` | `> 0` (1 / time) |
| `d_EX_loc0` | Natural turnover/death rate of local exhausted T cells `E_iX` | `> 0` (1 / time) |
| `d_E_chemo` | Chemotherapy-induced T-cell lymphodepletion death rate | `>= 0` (1 / time) |
| `Add_E_q` | Single-drug maximum chemo lymphodepletion kill rate on T cells | `>= 0` (1 / time) |
| `Add_E_int_q,r` | 2-way chemo interaction parameter for T-cell lymphodepletion | real number |
| `h_E_q` | T-cell-specific saturating Hill response to substance `q` | `[0, 1]` |
| `Influx_T_i(t)` | Blood-to-box extravasation flux of endogenous T cells into box `i` | cells / time `>= 0` |
| `Efflux_T_i(t)` | Exit flux of local active endogenous T cells from box `i` back to blood | cells / time `>= 0` |
| `k_inf_i` | Local vascular T-cell blood-entry rate constant per unit volume in box `i` | `>= 0` (1 / (time * volume)) |
| `k_eff_i` | Local active T-cell tissue exit rate constant in box `i` | `>= 0` (1 / time) |
| `c_ecm_T` | Physical ECM barrier hindrance coefficient for T-cell entry and movement | `>= 0` |
| `eta_T` | Maximum fold-increase in T-cell recruitment from `h_lysis` | `>= 0` |
| `p_evade(clone)` | Checkpoint / immune-evasion strength of cancer clone | `[0, 1]` |
| `phi_evade_i(t)` | Cancer-weighted local immune-evasion level in box `i` | `[0, 1]` |
| `eps_T` | Scale-invariant cell-density floor preventing division by zero | cells / volume `> 0` |
| `b_evade` | Strength with which tumor checkpoint evasion shields cancer cells from T-cell kill | `[0, 1]` |
| `mu_exh_0` | Baseline local T-cell exhaustion rate | `>= 0` (1 / time) |
| `mu_tumor_exh` | Maximum tumor-checkpoint-driven T-cell exhaustion rate | `>= 0` (1 / time) |
| `mu_exh_i(t)` | Total effective local T-cell exhaustion rate in box `i` | `>= 0` (1 / time) |
| `c_hyp_exh` | Hypoxia exhaustion amplification factor for endogenous T cells | `>= 0` |
| `c_acid_exh` | Acidosis exhaustion amplification factor for endogenous T cells | `>= 0` |
| `eta_PD1` | Local anti-PD-1/PD-L1 checkpoint blockade efficiency on endogenous T cells | `[0, 1]` |
| `eta_CTLA4_loc` | Local anti-CTLA-4 exhaustion-relief efficiency inside box `i` | `[0, 1]` |
| `mu_rec_0` | Baseline local T-cell exhaustion recovery rate | `>= 0` (1 / time) |
| `mu_rec_i(t)` | Effective local T-cell reinvigoration rate in box `i` | `>= 0` (1 / time) |
| `g_rec_PD1` | Anti-PD-1 fold-boost to local T-cell exhaustion recovery | `>= 0` |
| `g_rec_IL2` | Local IL-2 fold-boost to T-cell exhaustion recovery | `>= 0` |
| `rho_T_loc` | Local IL-2-driven active T-cell proliferation rate | `>= 0` (1 / time) |
| `Prolif_T_i(t)` | Local active endogenous T-cell proliferation flux in box `i` | cells / time `>= 0` |
| `D_T` | Active endogenous T-cell tissue crawling diffusivity | length^2 / time `>= 0` |
| `D_TX` | Exhausted endogenous T-cell tissue crawling diffusivity | length^2 / time `>= 0` |
| `chi_T` | Chemotactic sensitivity of active T cells toward `h_lysis` | `>= 0` |
| `J_TA_i_to_j(t)` | Directed face flux of active endogenous T cells from box `i` to neighbor `j` | cells / time `>= 0` |
| `J_TX_i_to_j(t)` | Directed face flux of exhausted endogenous T cells from box `i` to neighbor `j` | cells / time `>= 0` |
| `T_nbr_flux_iA(t)` | Net conservative neighbor flux of active endogenous T cells into box `i` | cells / time |
| `T_nbr_flux_iX(t)` | Net conservative neighbor flux of exhausted endogenous T cells into box `i` | cells / time |
| `r_imm_i(t)` | Local active T-cell-to-cancer-cell effector-to-target ratio in box `i` | `>= 0` |
| `r50_imm` | Half-maximal effector-to-target ratio for endogenous T-cell killing | `> 0` |
| `p_imm` | Hill steepness exponent for endogenous T-cell ratio killing | `> 0` |
| `h_imm(t, i)` | Ratio-dependent Hill killing signal for endogenous T cells in box `i` | `[0, 1]` |
| `A_imm` | Maximum endogenous T-cell-mediated per-cell death hazard rate | `>= 0` (1 / time) |
| `haz_death_Tcell_i(s, t)` | Endogenous T-cell killing hazard rate on live state `s` in box `i` | `>= 0` (1 / time) |

---

### Step 19: Engineered CAR-T Cells

**1. What this step does**

This step models engineered living CAR-T cell therapy delivered via IV infusion or direct intratumoral injection, capturing homeostatic expansion after lymphodepletion, central memory persistence, physical solid-tumor entry barriers, local antigen-driven expansion, exhaustion, antigen escape, and epitope spreading.

**2. The equations**

**a) Clonal target antigen expression and split delivery**

Each clone `clone` (and optionally resident healthy lineage `lineage` for local on-target bystander toxicity) carries CAR target expression `alpha_CAR(clone) in [0, 1]` (for dual-target tandem CAR-T: `alpha_CAR = 1 - (1 - alpha_CAR1) * (1 - alpha_CAR2)`). Clones mutating to `alpha_CAR = 0` escape CAR-T attack.

Local and global CAR-target cancer burden:

```text
N_CAR_pos_i(t) = Sum over s in Set_cancer of [ alpha_CAR(clone(s)) * N_i,s(t) ]
Ag_CAR_tot(t)  = Sum over i in Set_grid_active(t) of N_CAR_pos_i(t)
```

Split total CAR-T delivery rate `R_CAR(t)` into IV infusion and direct intratumoral injection (with depot weights `w_CAR_i >= 0`, `Sum over i of w_CAR_i = 1`):

```text
R_CAR(t)       = R_CAR_sys(t) + Sum over i in Set_grid_active(t) of R_CAR_inj(t, i)
R_CAR_inj(t,i) = w_CAR_i * R_CAR_loc(t)
```

For instantaneous boluses at `t0`: `E_CAR_c(t0+) = E_CAR_c(t0-) + Dose_CAR_sys` (IV) or `E_CAR_iA(t0+) = E_CAR_iA(t0-) + w_CAR_i * Dose_CAR_loc` (intratumoral, with carrier liquid volume entering `Q_inj_i(t)` in Step 13).

**b) Systemic blood pools: Circulating effector (`E_CAR_c`) and memory (`E_CAR_mem`)**

Using shared niche factor `f_niche(t)` from Step 18 and explicit 2-way synergy chemo-killing rates `d_CAR_chemo`, `d_mem_chemo` (set `Add_CAR_int = Add_mem_int = 0` if not needed):

```text
d_CAR_chemo(C_vec(t, comp)) = max( 0,
    Sum over q in Set_sub_dyn of [ Add_CAR_q * h_CAR_q(t, comp) ]
  + Sum over q < r in Set_sub_dyn of [ Add_CAR_int_q,r * h_CAR_q(t, comp) * h_CAR_r(t, comp) ] )

d_mem_chemo(C_vec(t, c))    = max( 0,
    Sum over q in Set_sub_dyn of [ Add_mem_q * h_mem_q(t, c) ]
  + Sum over q < r in Set_sub_dyn of [ Add_mem_int_q,r * h_mem_q(t, c) * h_mem_r(t, c) ] )

dE_CAR_c / dt = R_CAR_sys(t)
              + r_homeo_CAR * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_c(t)
              + r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
              - k_to_mem * E_CAR_c(t)
              - ( d_CAR_c0 + d_CAR_chemo(C_vec(t, c)) ) * E_CAR_c(t)
              - Sum over i in Set_grid_active(t) of Influx_CAR_i(t)
              + Sum over i in Set_grid_active(t) of Efflux_CAR_i(t)

dE_CAR_mem / dt = k_to_mem * E_CAR_c(t)
                + r_homeo_mem * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_mem(t)
                - r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
                - ( d_mem_0 + d_mem_chemo(C_vec(t, c)) ) * E_CAR_mem(t)
```

*(Set `k_to_mem = 0` if central memory CAR-T is omitted.)*

**c) Local voxel CAR-T pools: Active (`E_CAR_iA`) and exhausted (`E_CAR_iX`)**

Solid-tumor entry barrier, blood exchange, antigen-driven proliferation, exhaustion, reinvigoration, and neighbor spread:

```text
f_bar_i(t) = exp( -c_ecm_CAR * phi_ecm_i(t) ) * exp( -c_pres_CAR * max(0, P_fluid_i(t) - P_0) )

Influx_CAR_i(t) = k_inf_CAR_i * V_geom_i * f_bar_i(t) * ( 1 + eta_CAR_inf * h_lysis(t, i) ) * E_CAR_c(t)
Efflux_CAR_i(t) = k_eff_CAR_i * E_CAR_iA(t)

Prolif_CAR_i(t) = rho_CAR_loc * phi_crowd_imm_i(t) * ( 1 + g_IL2_CAR * h_IL2(t, i) )
                * ( 1 - eta_dex_CAR * h_dex(t, i) )
                * ( N_CAR_pos_i(t) / (K_prolif_CAR * V_geom_i + N_CAR_pos_i(t)) ) * E_CAR_iA(t)

mu_exh_CAR_i(t) = ( mu_tonic_CAR
                    + mu_ag_exh * ( N_CAR_pos_i(t) / (K_exh_CAR * V_geom_i + N_CAR_pos_i(t)) )
                    + mu_pdl1_CAR * phi_evade_i(t) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                * ( 1 + c_hyp_CAR * ( 1 - h_O2(t, i) ) + c_acid_CAR * h_add_acid(t, i) )

mu_rec_CAR_i(t) = mu_rec_CAR0 * ( 1 + g_rec_PD1_CAR * h_PD1(t, i) + g_rec_IL2_CAR * h_IL2(t, i) )
```

Conservative neighbor-to-neighbor spread (motility + chemotaxis + solid-pressure pushing + carrier fluid advection):

```text
J_CAR_A_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iA(t) / V_geom_i )
                  * ( D_CAR * exp( chi_CAR * ( h_lysis(t, j) - h_lysis(t, i) ) )
                      + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                  + rf_CAR * Q_fl_i_to_j * ( E_CAR_iA(t) / V_geom_i )

J_CAR_X_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iX(t) / V_geom_i )
                  * ( D_CARX + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                  + rf_CAR * Q_fl_i_to_j * ( E_CAR_iX(t) / V_geom_i )

CAR_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_CAR_A_j_to_i(t) - J_CAR_A_i_to_j(t) )
CAR_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_CAR_X_j_to_i(t) - J_CAR_X_i_to_j(t) )
```

Local CAR-T ODEs:

```text
dE_CAR_iA / dt = R_CAR_inj(t, i) + Influx_CAR_i(t) - Efflux_CAR_i(t) + Prolif_CAR_i(t)
               - mu_exh_CAR_i(t) * E_CAR_iA(t) + mu_rec_CAR_i(t) * E_CAR_iX(t)
               - ( d_CAR_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iA(t)
               + CAR_nbr_flux_iA(t)

dE_CAR_iX / dt = mu_exh_CAR_i(t) * E_CAR_iA(t) - mu_rec_CAR_i(t) * E_CAR_iX(t)
               - ( d_CARX_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iX(t)
               + CAR_nbr_flux_iX(t)
```

**d) CAR-T killing hazard (plugs into Step 7)**

For any live state `s` (cancer `clone(s)` or healthy `lineage(s)` if local on-target expression `alpha_CAR(lineage) > 0`):

```text
N_CAR_target_all_i(t) = N_cancer_i(t) + Sum over s in Set_healthy with alpha_CAR(s) > 0 of N_i,s(t)
r_CAR_i(t) = E_CAR_iA(t) / ( N_CAR_target_all_i(t) + eps_T * V_geom_i )
h_CAR(t, i) = ( r_CAR_i(t)^p_car ) / ( r_CAR_i(t)^p_car + r50_car^p_car )

haz_death_CAR_i(s, t) = A_CAR * alpha_CAR(s)
                      * ( 1 - b_pdl1_CAR * p_evade_eff(s) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                      * h_CAR(t, i)
```

where `p_evade_eff(s) = p_evade(clone(s))` for `s in Set_cancer` and `0` for `s in Set_healthy`.

**3. Intuition**

Solid tumors are much harder for CAR-T cells than blood cancers for four reasons captured here: (1) high interstitial pressure and dense collagen block CAR-T entry from blood (`f_bar_i`), which direct intratumoral injection (`R_CAR_inj`) bypasses; (2) chronic antigen exposure, PD-L1, hypoxia, and acid exhaust CAR-T cells (`mu_exh_CAR_i`); (3) clones can lose the target marker (`alpha_CAR = 0`); and (4) off-tumor expression causes systemic organ harm (`Step 15b`) and CRS (`Step 16`). At the same time, sharing `f_niche(t)` explains why pre-infusion lymphodepleting chemo helps CAR-T expand, and CAR-T killing feeds secondary tumor antigens into `Ag_tot(t)` (epitope spreading), waking up natural T cells against CAR-negative clones.

*[See term-by-term equation intuition ->](#intuition-for-step-19-engineered-car-t-cells)*

**4. Symbol list for Step 19**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `alpha_CAR(s)` | CAR target antigen expression on cancer clone `clone(s)` or healthy `lineage(s)` | `[0, 1]` |
| `N_CAR_pos_i(t)` | Local CAR-target-weighted cancer cell count in box `i` | `>= 0` (cells) |
| `Ag_CAR_tot(t)` | Global tumor CAR-target-weighted cancer cell count across all active boxes | `>= 0` (cells) |
| `R_CAR(t)` | Total CAR-T delivery rate (IV plus intratumoral) | `>= 0` (cells / time) |
| `R_CAR_sys(t)` | Systemic IV CAR-T infusion rate into blood pool `E_CAR_c` | `>= 0` (cells / time) |
| `R_CAR_loc(t)` | Total local intratumoral CAR-T injection rate | `>= 0` (cells / time) |
| `R_CAR_inj(t, i)` | Local intratumoral CAR-T injection rate into box `i` | `>= 0` (cells / time) |
| `w_CAR_i` | Spatial depot weight for intratumoral CAR-T injection into box `i` | `[0, 1]`, sums to 1 |
| `Dose_CAR_sys` | Instantaneous systemic IV CAR-T bolus dose | `>= 0` (cells) |
| `Dose_CAR_loc` | Instantaneous local intratumoral CAR-T bolus dose | `>= 0` (cells) |
| `E_CAR_c(t)` | Circulating effector CAR-T cell pool in blood | `>= 0` (cells) |
| `E_CAR_mem(t)` | Circulating central memory CAR-T cell pool in blood | `>= 0` (cells) |
| `E_CAR_iA(t)` | Local active CAR-T cell count inside box `i` | `>= 0` (cells) |
| `E_CAR_iX(t)` | Local exhausted CAR-T cell count inside box `i` | `>= 0` (cells) |
| `r_homeo_CAR` | Homeostatic expansion rate of circulating effector CAR-T cells | `>= 0` (1 / time) |
| `r_homeo_mem` | Homeostatic expansion rate of circulating central memory CAR-T cells | `>= 0` (1 / time) |
| `k_to_mem` | Differentiation rate from effector CAR-T to central memory CAR-T | `>= 0` (1 / time) |
| `r_react` | Reactivation rate from central memory CAR-T back to effector CAR-T | `>= 0` (1 / time) |
| `K_react` | Half-maximal global CAR-target burden for memory reactivation | `> 0` (cells) |
| `d_CAR_c0` | Natural turnover rate of circulating effector CAR-T cells | `> 0` (1 / time) |
| `d_mem_0` | Natural turnover rate of circulating central memory CAR-T cells | `> 0` (1 / time) |
| `d_CAR_loc0` | Natural turnover rate of local active CAR-T cells | `> 0` (1 / time) |
| `d_CARX_loc0` | Natural turnover rate of local exhausted CAR-T cells | `> 0` (1 / time) |
| `d_CAR_chemo` | Chemotherapy-induced killing rate of active and exhausted CAR-T cells | `>= 0` (1 / time) |
| `d_mem_chemo` | Chemotherapy-induced killing rate of central memory CAR-T cells | `>= 0` (1 / time) |
| `Add_CAR_q` | Single-drug maximum chemo kill rate on effector CAR-T cells for substance `q` | `>= 0` (1 / time) |
| `Add_CAR_int_q,r` | 2-way chemo interaction parameter for effector CAR-T cell killing | real number |
| `Add_mem_q` | Single-drug maximum chemo kill rate on memory CAR-T cells for substance `q` | `>= 0` (1 / time) |
| `Add_mem_int_q,r` | 2-way chemo interaction parameter for memory CAR-T cell killing | real number |
| `eta_dex_CAR` | Corticosteroid (`dex`) suppression efficiency on CAR-T expansion | `[0, 1]` |
| `f_bar_i(t)` | Solid-tumor physical entry barrier factor (ECM and fluid pressure) in box `i` | `(0, 1]` |
| `c_ecm_CAR` | Physical ECM hindrance coefficient blocking CAR-T entry and spread | `>= 0` |
| `c_pres_CAR` | Fluid-pressure exclusion sensitivity blocking CAR-T extravasation from blood | `>= 0` (1 / pressure) |
| `k_inf_CAR_i` | Blood-to-box CAR-T extravasation rate constant per unit volume in box `i` | `>= 0` (1 / (time * volume)) |
| `k_eff_CAR_i` | Local CAR-T tissue exit rate constant back to blood from box `i` | `>= 0` (1 / time) |
| `eta_CAR_inf` | Maximum fold-increase in CAR-T vascular recruitment from `h_lysis` | `>= 0` |
| `Prolif_CAR_i(t)` | Local antigen-driven proliferation flux of active CAR-T cells in box `i` | `>= 0` (cells / time) |
| `rho_CAR_loc` | Maximum local intratumoral CAR-T division rate | `>= 0` (1 / time) |
| `K_prolif_CAR` | Half-maximal CAR-target cancer density for local CAR-T proliferation | `> 0` (cells / volume) |
| `g_IL2_CAR` | Local IL-2 fold-boost to intratumoral CAR-T proliferation | `>= 0` |
| `mu_exh_CAR_i(t)` | Total local CAR-T exhaustion rate in box `i` | `>= 0` (1 / time) |
| `mu_tonic_CAR` | Spontaneous tonic-signaling CAR-T exhaustion rate | `>= 0` (1 / time) |
| `mu_ag_exh` | Maximum chronic antigen-driven CAR-T exhaustion rate | `>= 0` (1 / time) |
| `K_exh_CAR` | Half-maximal CAR-target cancer density for antigen-driven exhaustion | `> 0` (cells / volume) |
| `mu_pdl1_CAR` | Maximum tumor PD-L1-driven CAR-T exhaustion rate | `>= 0` (1 / time) |
| `eta_PD1_CAR` | Local anti-PD-1 checkpoint blockade efficiency protecting CAR-T cells | `[0, 1]` |
| `c_hyp_CAR` | Hypoxia amplification factor for CAR-T exhaustion | `>= 0` |
| `c_acid_CAR` | Acidosis amplification factor for CAR-T exhaustion | `>= 0` |
| `mu_rec_CAR_i(t)` | Effective local CAR-T exhaustion recovery (reinvigoration) rate in box `i` | `>= 0` (1 / time) |
| `mu_rec_CAR0` | Baseline natural CAR-T exhaustion recovery rate | `>= 0` (1 / time) |
| `g_rec_PD1_CAR` | Anti-PD-1 fold-boost to CAR-T exhaustion recovery | `>= 0` |
| `g_rec_IL2_CAR` | Local IL-2 fold-boost to CAR-T exhaustion recovery | `>= 0` |
| `D_CAR` | Active CAR-T cell tissue crawling diffusivity | `>= 0` (length^2 / time) |
| `D_CARX` | Exhausted CAR-T cell tissue crawling diffusivity | `>= 0` (length^2 / time) |
| `chi_CAR` | Chemotactic sensitivity of active CAR-T cells toward `h_lysis` | `>= 0` |
| `mu_CAR_adv` | Solid-pressure mechanical pushing mobility of CAR-T cells | `>= 0` (length^2 / (pressure * time)) |
| `rf_CAR` | Convective fluid-drag carry factor for CAR-T cells riding on `Q_fl_i_to_j` | `[0, 1]` |
| `J_CAR_A_i_to_j(t)` | Directed face flux of active CAR-T cells from box `i` to neighbor `j` | `>= 0` (cells / time) |
| `J_CAR_X_i_to_j(t)` | Directed face flux of exhausted CAR-T cells from box `i` to neighbor `j` | `>= 0` (cells / time) |
| `CAR_nbr_flux_iA(t)` | Net conservative neighbor flux of active CAR-T cells into box `i` | cells / time |
| `CAR_nbr_flux_iX(t)` | Net conservative neighbor flux of exhausted CAR-T cells into box `i` | cells / time |
| `N_CAR_target_all_i(t)` | Total cancer plus CAR-target-expressing healthy cells in box `i` | integer `>= 0` |
| `r_CAR_i(t)` | Local active CAR-T to target-cell ratio in box `i` | `>= 0` |
| `r50_car` | Half-maximal CAR-T-to-target ratio for killing | `> 0` |
| `p_car` | Hill steepness exponent for CAR-T ratio killing | `> 0` |
| `h_CAR(t, i)` | Saturating Hill killing signal for CAR-T cells in box `i` | `[0, 1]` |
| `A_CAR` | Maximum CAR-T-mediated cell death hazard rate | `>= 0` (1 / time) |
| `b_pdl1_CAR` | Strength with which tumor checkpoint evasion suppresses CAR-T killing | `[0, 1]` |
| `haz_death_CAR_i(s, t)` | Additive Stage 1 cell death hazard from local active CAR-T killing | `>= 0` (1 / time) |

---

### Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)

**1. What this step does**

This step applies discrete, scheduled physical interventions at specific times: cutting tissue out (surgery), destroying tissue in place (cryoablation / thermal ablation), or delivering fractionated ionizing radiation (radiotherapy).

**2. The equations**

**a) Case A: Surgical resection at time `t_int`**

Target a 3D set of boxes `Set_int` with affected fraction `f_int_i in [0, 1]` (`1` inside resection zone, `0 < f_int_i < 1` along surgical margins for R0/R1 resection):

```text
For every i in Set_int:
  N_i,s(t_int+) ~ Binomial( N_i,s(t_int-), 1 - f_int_i )    (or Round( (1 - f_int_i) * N_i,s(t_int-) ))
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX, ECMamt_i, VolDead_i, VolOther_i, Amt_q(t_int-, i) by (1 - f_int_i).
```

Handle the vacated physical space using one of two surgical closure options:
- **Option A1 (Resection cavity retained, default):** Keep boxes active and fill vacated space with seroma/surgical fluid so `V_phys_i(t_int+) = V_geom_i` and `P_fluid_i = P_0`:

```text
V_phys_remaining_i = ( 1 - f_int_i ) * V_phys_i(t_int-).
VolFluid_i(t_int+) = max(VolFluid_min_i, ( 1 - f_int_i ) * VolFluid_i(t_int-) + max( 0, V_geom_i - V_phys_remaining_i))
```

Recompute `V_phys_i(t_int+)`. For any box i in Set_Nc \ Set_loc_q, subtract the excised drug amount `f_int_i * Amt_q(t_int-, i)` from `Amt_q(t_int-, c)` to conserve systemic mass. If fully excised (`f_int_i = 1`), also reclassify i from Set_Nc to Set_Np (`L_vasc_i -> 0`) and subtract `AV_q(i)` from `AV_q(c)`.


- **Option A2 (Sutured / closed excision):** Mark fully excised boxes (`f_int_i = 1`) inactive, subtract their `AV_q(i)` and `Amt_q` from `c` if in `Set_Nc`, and reconnect opposing margin boxes across the stitched seam by updating `Nbr_i`, `Area_ij`, `d_ij`, and `k_diff_q`.

*(Octree merge note: Deleting boxes breaks complete 8-sibling groups touching the stitched seam; lock any incomplete sibling group adjacent to the seam against 8-to-1 merges in Step 14.)*

**b) Case B: In-situ local ablation (cryoablation, RFA, microwave, HIFU) at time `t_int`**

Boxes in `Set_int` stay active; fraction `f_int_i` of live cells are killed in place:

```text
For every i in Set_int and s in Set_live:
  TrueDeath_ablate_i,s ~ Binomial( N_i,s(t_int-), f_int_i )   (or Round( f_int_i * N_i,s(t_int-) ))
  N_i,s(t_int+)        = N_i,s(t_int-) - TrueDeath_ablate_i,s
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX by (1 - f_int_i).
```

Feed `TrueDeath_ablate_i,s` with `mode = ablation_necrosis` into `VolDead_inflow_i`, `deathWaterRate_i` (Step 11), `Prod_lysis` (Step 17c), and `Ag_tot` (Step 18a). In lethal core boxes (`f_int_i` near `1`), reclassify `Set_Nc -> Set_Np` (updating `AV_q(c)` and `Amt_q(t, c)`), drop `L_vasc_i` and `k_inf_i` toward `0` (vascular collapse), and leave `ECMamt_i` in place as denatured scaffold.

Immediate post-intervention updates at t_int+:
- Add `TrueDeath_ablate_i,s` into `TrueDeath_i,s(t + dt, mode)` so the next step's `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) include these intervention deaths.
- Immediately add `VolDead_inflow_i` to `VolDead_i` and `deathWaterRate_i * dt` to `VolFluid_i`, then recompute `VolCell_i` and `V_phys_i`.

**c) Case C: Fractionated radiotherapy at scheduled fraction times `t_rad`**

Given a 3D voxel radiation dose map `d_rad_i >= 0` (in Gy) across active tumor and healthy-margin boxes `i`:

*1) Oxygen Enhancement Ratio (OER) and state-specific effective biological dose:*

```text
OER_factor_i(t_rad) = ( 1 + (OER_max - 1) * h_O2(t_rad, i) ) / OER_max
d_eff_i,s           = d_rad_i * OER_factor_i(t_rad) * s_rad(s)
```

where `OER_max` is typically `2.5` to `3.0` (hypoxic `Set_Np` cores are 2.5 to 3x more radioresistant), and `s_rad(s) > 0` captures phase, clone, and maturity sensitivity (highest in `G2M`, lowest in `S` and radioresistant/stem-like states).

*2) Prompt irreparable lethal hit (Linear-Quadratic term):*

*(Calibration note: `alpha_rad(s)` and `beta_rad(s)` govern ONLY prompt, irreparable cell death at `t_rad`. Delayed clonogenic death via mitotic catastrophe and apoptosis is resolved afterward by the Markov chain following the `dmg_DNA` jump in part 3 below, so prompt LQ parameters and delayed Markov parameters must be calibrated jointly to avoid double-counting total radiation kill.)*

```text
p_lethal_i,s      = 1 - exp( -( alpha_rad(s) * d_eff_i,s + beta_rad(s) * d_eff_i,s^2 ) )
TrueDeath_rad_i,s ~ Binomial( N_i,s(t_rad-), p_lethal_i,s )
N_i,s_surv        = N_i,s(t_rad-) - TrueDeath_rad_i,s
```

*3) Sub-lethal upward `dmg_DNA` jump for surviving cells:*

```text
mu_dna_i,s = lam_dna1(s) * d_eff_i,s + lam_dna2(s) * d_eff_i,s^2
jump_max   = max_DNA - dmg_DNA(s)
```

If `jump_max = 0`, all `N_i,s_surv` remain at `max_DNA`. If `jump_max > 0`, compute normalized truncated-Poisson jump probabilities for `jump_r = 0, 1, ..., jump_max`:

```text
p_jump_i,s(jump_r)   = exp( -mu_dna_i,s ) * ( mu_dna_i,s^jump_r / jump_r! )   for jump_r = 0, ..., jump_max - 1
p_jump_i,s(jump_max) = 1 - Sum over jump_r = 0 to (jump_max - 1) of p_jump_i,s(jump_r)

( J_rad_i,s,0, ..., J_rad_i,s,jump_max ) ~ Multinomial( N_i,s_surv, ( p_jump_i,s(0), ..., p_jump_i,s(jump_max) ) )
```
*(Compute count-weighted `cellSize_i,s_jump` simultaneously from pre-radiation `cellSize_i,s(t_rad-)` across all source states `s` jumping into `s_jump`, including cells staying at `jump_r = 0`, so update order cannot bias cell volumes.)*

Move each `J_rad_i,s,jump_r` immediately into state `s_jump` with `dmg_DNA(s_jump) = dmg_DNA(s) + jump_r` (keeping `dmg_phys`, `phase`, `clone`/`lineage`, `mat` unchanged; update `cellSize_i,s_jump` by count-weighted average if cell sizes differ). Feed `TrueDeath_rad_i,s` with `mode = rad_death` into Steps 11, 17c, and 18a. Standard fractionated doses (~1.8 to 2.5 Gy) keep vessels open (`Set_Nc` stays intact, enabling reoxygenation and immune entry; optional vascular injury applies only for ultra-high single-fraction SBRT > 8 to 10 Gy).

*4) Continuous immune pools and Organ-at-Risk (OAR) radiation impulses:*

```text
For each local immune pool Pool_i in {Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX} in box i:
  d_eff_i,Pool       = d_rad_i * OER_factor_i(t_rad)
  Pool_i(t_rad+)     = Pool_i(t_rad-) * exp( -( alpha_rad_Pool * d_eff_i,Pool + beta_rad_Pool * d_eff_i,Pool^2 ) )

For each slow organ org receiving equivalent beam dose d_rad_org >= 0:
  Dmg_org(t_rad+)    = Dmg_org(t_rad-) + kap_rad_org * ( alpha_rad_org * d_rad_org + beta_rad_org * d_rad_org^2 )

For each Friberg tissue u intersected by beam dose d_rad_u >= 0:
  Stem_u(t_rad+)     = Stem_u(t_rad-) * exp( -( alpha_rad_u * d_rad_u + beta_rad_u * d_rad_u^2 ) )
```
Immediate post-intervention updates at t_rad+:
- Add `TrueDeath_rad_i,s` into `TrueDeath_i,s(t + dt, mode)` so the next step's `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) include these intervention deaths.
- Immediately add `VolDead_inflow_i` to `VolDead_i` and `deathWaterRate_i * dt` to `VolFluid_i`, then recompute `VolCell_i` and `V_phys_i`.

**3. Intuition**

Surgery physically removes tissue (leaving either a fluid-filled cavity or a stitched seam and possible microscopic leftover margin cells). Ablation kills cells in place and collapses vessels, flooding the area with dead debris and immune alarms. Radiotherapy works completely differently: it mainly breaks DNA (`dmg_DNA`), hits oxygenated `G2M` cells much harder than hypoxic `S`-phase cells, and relies on repeated small daily doses so healthy margin cells can repair `dmg_DNA` faster between fractions while killing the outer rim lets oxygen penetrate deeper into the core (reoxygenation).

*[See term-by-term equation intuition ->](#intuition-for-step-20-physical-interventions-surgery-ablation-and-radiotherapy)*

**4. Symbol list for Step 20**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `t_int` | Scheduled time of surgical resection or local ablation | time `>= 0` |
| `t_rad` | Scheduled time of a radiotherapy fraction | time `>= 0` |
| `Set_int` | Set of 3D grid boxes targeted by surgery or local ablation | subset of `Set_grid_active(t)` |
| `f_int_i` | Fraction of box `i` excised (surgery) or killed in place (ablation) at `t_int` | `[0, 1]` |
| `TrueDeath_ablate_i,s` | Integer count of state `s` cells killed instantaneously by ablation in box `i` | integer `>= 0` |
| `TrueDeath_rad_i,s` | Integer count of state `s` cells killed by a prompt lethal radiation hit in box `i` | integer `>= 0` |
| `d_rad_i` | Physical radiation dose delivered to box `i` at `t_rad` | Gy `>= 0` |
| `d_rad_org` | Equivalent radiation beam dose delivered to slow organ `org` at `t_rad` | Gy `>= 0` |
| `d_rad_u` | Equivalent radiation beam dose delivered to fast-renewing Friberg tissue `u` at `t_rad` | Gy `>= 0` |
| `OER_max` | Maximum Oxygen Enhancement Ratio (typically `2.5` to `3.0`) | `> 1` |
| `OER_factor_i(t_rad)` | Local oxygen-dependent radiosensitivity scaling factor in box `i` | `(0, 1]` |
| `s_rad(s)` | Intrinsic radiosensitivity multiplier of cell state `s` | `> 0` |
| `d_eff_i,s` | Oxygen- and state-adjusted effective biological radiation dose in box `i` | Gy `>= 0` |
| `alpha_rad(s)` | Linear (single-track) prompt lethal radiation sensitivity of cell state `s` | `>= 0` (1 / Gy) |
| `beta_rad(s)` | Quadratic (two-track) prompt lethal radiation sensitivity of cell state `s` | `>= 0` (1 / Gy^2) |
| `p_lethal_i,s` | Prompt irreparable radiation kill probability for state `s` in box `i` | `[0, 1]` |
| `N_i,s_surv` | Integer count of state `s` cells surviving the prompt lethal hit at `t_rad` | integer `>= 0` |
| `lam_dna1(s)` | Linear (single-track) sub-lethal DNA-break intensity parameter for state `s` | `>= 0` (1 / Gy) |
| `lam_dna2(s)` | Quadratic (two-track) sub-lethal DNA-break intensity parameter for state `s` | `>= 0` (1 / Gy^2) |
| `mu_dna_i,s` | Expected sub-lethal upward `dmg_DNA` jump intensity for state `s` in box `i` | `>= 0` |
| `jump_r` | Discrete upward `dmg_DNA` jump size at `t_rad` | integer `0, 1, ..., jump_max` |
| `jump_max` | Maximum remaining upward `dmg_DNA` headroom (`max_DNA - dmg_DNA(s)`) | integer `>= 0` |
| `p_jump_i,s(jump_r)` | Normalized truncated-Poisson probability of jumping `jump_r` levels on `dmg_DNA` | `[0, 1]` |
| `J_rad_i,s,jump_r` | Integer count of surviving state `s` cells jumping up by `jump_r` levels on `dmg_DNA` | integer `>= 0` |
| `alpha_rad_Pool` | Linear radiation kill sensitivity of local continuous immune pool `Pool_i` | `>= 0` (1 / Gy) |
| `beta_rad_Pool` | Quadratic radiation kill sensitivity of local continuous immune pool `Pool_i` | `>= 0` (1 / Gy^2) |
| `kap_rad_org` | Scaling factor converting slow-organ LQ radiation effect into `Dmg_org` impulse | `>= 0` |
| `alpha_rad_org` | Linear radiation damage sensitivity of slow organ `org` | `>= 0` (1 / Gy) |
| `beta_rad_org` | Quadratic radiation damage sensitivity of slow organ `org` | `>= 0` (1 / Gy^2) |
| `alpha_rad_u` | Linear radiation kill sensitivity of Friberg stem cells in tissue `u` | `>= 0` (1 / Gy) |
| `beta_rad_u` | Quadratic radiation kill sensitivity of Friberg stem cells in tissue `u` | `>= 0` (1 / Gy^2) |

---

### Step 21: Order of Calculations Inside One Time Step

**1. What this step does**

This step locks the exact execution sequence inside one discrete step `[t, t + dt]` so there are zero circular dependencies between PK transport, immune ODEs, fluid pressure, Markov cell transitions, cell migration, interventions, and octree mesh updates.

**2. The equations**

```text
EXECUTION ORDER FOR ONE STEP [t, t + dt]:

Step 0 (Mechanical Pressures, Crowding, and Conservative Fluid Fluxes at time t):
  1. Using known volumes at time t, compute phi_solid_i(t), phi_crowd_i(s, t), phi_crowd_imm_i(t),
     P_solid_i(t) (Step 12), and P_fluid_i(t) (Step 13).
  2. Compute raw Starling/lymphatic/Darcy fluxes, apply symmetric outflow limiter beta_fl_i,
     add external injection carrier fluid Q_inj_i(t), and obtain netFluidEx_i(t) and
     Q_fl_i_to_j, Q_vasc_eff_i, Q_lymph_eff_i (Step 13).

Step 1 (Continuous PK, Systemic Toxicity, Immune, and CRS ODEs over [t, t + dt]):
  1a. Linear PK ODEs: Using start-of-step Dmg_org(t), N_i,s(t), h_O2(t, i), previous step's
      TrueDeath_i,s(t, mode), and the fresh Step 0 fluid fluxes (held quasi-static):
      - Update k_elim_q(t), k_bind_q(i), Prod_q(t, i) (MMP, acid, lysis, local prodrug), and Ag_tot(t).
      - Integrate the linear PK ODEs (Steps 9, 10, 17) over [t, t + dt] to obtain C_q(u, i).
  1b. Jointly Coupled Toxicity, Immune, and CRS ODEs: Driven by C_q(u, i) from Step 1a and
      Step 0 crowding/pressures/fluxes, integrate the coupled continuous ODE system
      (Stem_u, Tr_u, W_u, Dmg_org, Mac_i, E_c, E_iA, E_iX, E_CAR_c, E_CAR_mem, E_CAR_iA, E_CAR_iX, C_CRS)
      jointly over [t, t + dt] (Steps 11, 15, 16, 18, 19).

Step 2 (Local Markov Cell Fate and Physical Volume Updates):
  1. Using C_q(u, i) on [t, t + dt], phi_crowd_i(s, t), and Step 1b immune trajectories,
     compute Stage 1/2/3 transition probabilities Trans_i(s, s_next) (Steps 6 and 7).
  2. Draw Multinomial transition counts Count_i(s, :) to obtain N_i,s_local(t + dt),
     Birth_i,s, DivParent_i,s, and TrueDeath_i,s(t + dt, mode) (Step 8).
  3. Compute VolDead_inflow_i, deathWaterRate_i, and updated VolDead_i(t + dt) (Step 11.4).
  4. Update ECMamt_i(t + dt) and VolECM_i(t + dt) (Step 11.2).
  5. Compute dV_mitosis_water_i, apply the VolFluid_min_i swelling cap alpha_swell_i to finalize
     cellSize_i,s(t + dt) and cellWaterShift_i(t), and update VolFluid_i(t + dt) (Step 11.1, 11.3).

Step 3 (Spatial Cell Migration and Final Step Volumes):
  1. Compute active crawling + solid-pressure pushing rates r_mig_ij,s(t) (Step 12; using sub-steps
     dt_sub if required by the finest-box CFL stability condition).
  2. Draw Binomial/Multinomial fluxes F_mig_i_to_j,s(t), update N_i,s(t + dt), and apply the
     count-weighted cellSize_i,s update so cellular volume is conserved across faces (Step 12).
  3. Recompute VolCell_i(t + dt) (including updated Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX)
     and final V_phys_i(t + dt) (Step 11).

Step 4 (Scheduled Physical Interventions, if any occur at t + dt):
  - Apply Case A (Surgery), Case B (Ablation), or Case C (Radiotherapy) impulse operators (Step 20).

Step 5 (Adaptive Octree Grid Maintenance and Margin Buffer Check):
  1. Compute Dissim_ij and Het_i; run 1-to-8 splits first, then 8-to-1 merges (Step 14).
  2. If cancer cells approach the outer boundary of D_domain, append new healthy-margin boxes.
  3. Advance t <- t + dt and repeat until t = T.
```

**3. Intuition**

In a coupled biological system, almost everything affects everything else: drug levels change cell deaths, cell deaths change lysis signals and debris volume, debris volume changes fluid pressure, and fluid pressure changes drug drag and immune entry. If you tried to update all of these simultaneously in an arbitrary order, you would hit circular dependencies, nonlinear PK equations, or conservation leaks. Each stage in Step 21 sits in its exact slot for a specific mathematical reason:

- **Why Step 0 (Pressures, Crowding, and Fluid Fluxes) goes first:** Everything in Step 0 depends *only* on tissue volumes already known at the start of the step (`t`), yet its outputs are needed by almost every downstream layer-convective drug drag (`Q_fl_i_to_j`) in Step 1a, CAR-T entry barriers (`P_fluid_i`), solid pushing (`P_solid_i`), and immune crowding (`phi_crowd_imm_i`) in Step 1b, Markov division brakes (`phi_crowd_i`) in Step 2, and interstitial water balance (`netFluidEx_i`) in Step 2.5. Computing them first feeds every later step from one consistent mechanical snapshot.
- **Why Step 1 splits into 1a (Linear PK) followed by 1b (Joint Toxicity, Immune, and CRS ODEs):** Holding start-of-step `k_elim_q(t)`, `k_bind_q`, `Prod_q`, and Step 0 fluid fluxes quasi-static-and using *lagged* death counts `TrueDeath_i,s(t, mode)` from `[t - dt, t]`-breaks the PK-to-death circular loop and keeps the entire PK transport system in Step 1a strictly **linear**, fast, and exact over `[t, t + dt]`. Step 1b then takes those continuous concentration curves `C_q(u, i)` and integrates bone marrow (`W_u`), slow organs (`Dmg_org`), macrophages (`Mac_i`), T cells (`E_c`, `E_iA`, `E_iX`), CAR-T pools (`E_CAR`), and cytokines (`C_CRS`) **jointly** as one coupled ODE system, because they feed into one another continuously (`W_marrow` supplies `Mac_i` and `E_c`; `Mac_i` and `E_CAR_iA` drive `C_CRS`; `C_CRS` suppresses `W_u` and injures `Dmg_org`).
- **Why Step 2 (Local Markov Fate and Volume Caps) runs in strict internal order before Step 3 (Migration):** Using the full `[t, t + dt]` drug and immune trajectories from Step 1 gives accurate competing-risks probabilities even during sharp drug spikes. Inside Step 2, resolving `TrueDeath_i,s` and `deathWaterRate_i` *before* mitotic water draw (`dV_mitosis_water_i`) and the swelling cap (`alpha_swell_i`) guarantees `VolFluid_i(t + dt) >= VolFluid_min_i` strictly-water can never go negative. Running local state transitions before Step 3 spatial migration (standard operator splitting for small `dt`) ensures cells finish changing state and swelling locally, then carry their exact updated `cellSize_i,s` across box faces via count-weighted averaging before final `VolCell_i` and `V_phys_i` are summed with Step 1b's updated immune counts.
- **Why Step 4 (Physical Interventions) and Step 5 (Octree Split/Merge) run last:** Surgery, ablation, and radiotherapy act as clean discrete impulse operators at `t + dt`, immediately reconciling post-intervention `VolDead_i`, `VolFluid_i`, `VolCell_i`, `V_phys_i`, and adding intervention deaths into `TrueDeath_i,s(t + dt, mode)`. Running octree maintenance dead last (splits before merges, followed by the outer `D_domain` margin check) ensures the adaptive grid immediately refines any newly created surgical margin, ablation rim, radiation front, or freshly invaded margin box-while conservatively transferring `TrueDeath_i,s(t + dt, mode)` across splits and merges so the next tick's Step 1a receives the exact death signal with zero loss.

Together, this strict causal sequence keeps PK linear inside each step, eliminates every circular feedback loop, and preserves exact drug mass, water volume, tissue volume, and integer cell conservation at every tick of the clock.

**4. Symbol list for Step 21**

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `t` | Current simulation time | time `>= 0` |
| `dt` | Outer discrete time step size | `> 0` |
| `T` | Total simulation horizon | `> 0` |
| `u` (inside integrals) | Dummy continuous time variable inside `[t, t + dt]` | `[t, t + dt]` |


---

## Equation-by-Equation Intuition

This section breaks down the main equations from Steps 1 to 21 term by term-explaining *why* each piece has its mathematical shape and what happens at the extremes. Trivial sums and bookkeeping identities are skipped.

---

### Intuition for Step 7: Hazard Rates and Single-Step Transition Probabilities

*[<- Back to Step 7 Equations](#step-7-hazard-rates-and-single-step-transition-probabilities)*

---

#### Equation 7.1: Saturating Hill Response and Healthy-Baseline Centering

**Master equations:**

```text
h_q(t, i)  = ( C_q(t, i)^hill_q ) / ( C_q(t, i)^hill_q + EC50_q^hill_q )
dh_q(t, i) = h_q(t, i) - h_ref_q

h_add_q(t, i) = h_q(t, i)                          if q in Set_sub_dyn
h_add_q(t, i) = max( 0, h_ref_q - h_q(t, i) )      if q in Set_sub_homeo
h_add_q(t, i) = max( 0, h_q(t, i) - h_ref_q )      if q in Set_sub_endo
```

**High-level structure:** First convert raw physical concentration `C_q` (which can range from `0` to huge numbers in different units) into a bounded biological signal `h_q` in `[0, 1]`. Then shift that signal relative to normal healthy blood (`h_ref_q`) so that a healthy, drug-free box produces zero artificial chemical push.

##### Part A - The Saturating Hill Curve (`h_q`)

```text
h_q(t, i) = ( C_q(t, i)^hill_q ) / ( C_q(t, i)^hill_q + EC50_q^hill_q )
```

- **Why this term exists:** Cells sense drugs, oxygen, and nutrients through receptors and enzymes that eventually fill up. Doubling an already huge drug concentration does not double the biological effect forever.
- **Why this math form:** Dividing `C_q^hill_q` by `C_q^hill_q + EC50_q^hill_q` compresses any non-negative concentration smoothly into `[0, 1]`, cancels concentration units, and lets `hill_q` tune how switch-like the response is.
- **Edge cases:**
  - *When `C_q = 0`:* `h_q = 0` (no signal).
  - *When `C_q = EC50_q`:* `h_q = 0.5` (exact half-maximal response, regardless of `hill_q`).
  - *When `C_q >> EC50_q`:* `C_q^hill_q` dominates the denominator, so `h_q -> 1` (full receptor saturation).

##### Part B - Healthy-Baseline Centering (`h_ref_q` and `dh_q`)

```text
h_ref_q    = 0                                                                 if q in Set_sub_dyn
h_ref_q    = ( C_homeo_q^hill_q ) / ( C_homeo_q^hill_q + EC50_q^hill_q )       if q in Set_sub_homeo U Set_sub_endo
dh_q(t, i) = h_q(t, i) - h_ref_q
```

- **Why this term exists:** Baseline natural rates `haz0` are defined for a normal, well-oxygenated, drug-free tissue. Without subtracting `h_ref_q`, normal blood oxygen, glucose, and baseline blood pH (`C_homeo_acid > 0`) would have non-zero `h_q` and distort `haz0` even in completely healthy tissue.
- **Why this math form:** Subtracting `h_ref_q` centers every substance at `dh_q = 0` under normal healthy blood conditions. Negative `dh_q` means a drop below normal (like hypoxia or starvation); positive `dh_q` means a rise above normal (like drug presence or excess acidity).
- **Edge case:** For zero-baseline endogenous signals like `MMP` and `lysis`, `C_homeo_q = 0` automatically gives `h_ref_q = 0`, so `dh_q = h_q`.

##### Part C - Non-Negative Additive Drive (`h_add_q`)

```text
h_add_q(t, i) = h_q(t, i)                          if q in Set_sub_dyn
h_add_q(t, i) = max( 0, h_ref_q - h_q(t, i) )      if q in Set_sub_homeo   (hypoxia / starvation deficit)
h_add_q(t, i) = max( 0, h_q(t, i) - h_ref_q )      if q in Set_sub_endo    (excess above baseline)
```

- **Why this term exists:** The additive hazard pathway (Equation 7.2) should only turn ON when a harmful stressor is present, and stay strictly `0` at healthy baseline.
- **Why this math form:** The three categories cause stress in opposite directions:
  - *Drugs (`Set_sub_dyn`):* presence itself is the stressor (`h_q`).
  - *Oxygen/nutrients (`Set_sub_homeo`):* **shortage** below normal blood level is the stressor (`h_ref_q - h_q`), clamped at `0` so extra oxygen never creates a negative hazard.
  - *Endogenous byproducts (`Set_sub_endo`):* **excess** above normal blood level is the stressor (`h_q - h_ref_q`), preventing normal arterial pH from triggering acid-induced cell death.
- **Edge case:** In healthy drug-free tissue (`C_q = 0` for drugs, `C_q = C_homeo_q` for oxygen/nutrients/acid), `h_add_q = 0` for every single substance.

**How the parts interact:** `dh_q` is signed (`[-1, 1]`) so it can both speed up and slow down natural rates in the multiplicative exponent, whereas `h_add_q` is strictly non-negative (`[0, 1]`) so direct stress pathways only turn on when a drug, shortage, or excess byproduct actually appears.

**Symbol Intuition Table (Shared Across Equation 7.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `C_q(t, i)` | A | Local concentration of substance `q` in box `i` | Drives `h_q` smoothly from `0` toward `1`; at `0`, `h_q = 0` |
| `EC50_q` | A, B | Potency threshold (concentration needed for 50% effect) | Higher `EC50_q` means the cell is less sensitive (needs more substance to react) |
| `hill_q` | A, B | Cooperativity / steepness of the dose-response curve | Higher `hill_q` turns a gradual slope into a sharp on/off switch around `EC50_q` |
| `h_ref_q` | B, C | Normal healthy blood Hill level | Shifts the "neutral zero point" where natural baseline `haz0` applies |
| `dh_q(t, i)` | B | Signed deviation from healthy baseline | `> 0` pushes multiplicative effects one way; `< 0` pushes the opposite way; `0` leaves `haz0` untouched |
| `h_add_q(t, i)` | C | Pure stress magnitude above (or below) healthy baseline | Directly turns on additive drug/hypoxia/acid pathways; at `0`, additive term turns off |

---

#### Equation 7.2: General Chemical Hazard Rate Formula (`haz1_chem_i`)

**Master equation:**

```text
haz1_chem_i(s, e1, t) =
    haz0(s, e1) * exp( Sum over q in Set_sub of [ Beta_mult(s, e1, q) * dh_q(t, i) ]
                       + Sum over q < r in Set_sub of [ Beta_int(s, e1, q, r) * dh_q(t, i) * dh_r(t, i) ] )
  + max( 0, Sum over q in Set_sub of [ Add_haz(s, e1, q) * h_add_q(t, i) ]
            + Sum over q < r in Set_sub of [ Add_int(s, e1, q, r) * h_add_q(t, i) * h_add_r(t, i) ] )
```

**High-level structure:** `Total chemical hazard = (Part A: Scaled natural rate) + (Part B: Brand-new direct drug/stress rate)`. In continuous-time competing risks, independent parallel mechanisms simply add their hazard rates together.

##### Part A - Modulated Natural Rate (`haz0 * exp(...)`)

```text
haz0(s, e1) * exp( Sum over q of [ Beta_mult(s, e1, q) * dh_q ]
                   + Sum over q < r of [ Beta_int(s, e1, q, r) * dh_q * dh_r ] )
```

- **Why this term exists:** Many substances do not invent a new event-they speed up or slow down a process the cell already does naturally (e.g., cytostatic chemo slowing division, PARP inhibitors slowing DNA repair, or hypoxia stalling growth).
- **Why this math form:** Wrapping sensitivities inside `exp(...)` solves three problems at once:
  1. *Neutral at baseline:* When `dh_q = 0`, `exp(0) = 1`, leaving `haz0` completely unchanged.
  2. *Strictly positive under inhibition:* Even strong inhibitors (`Beta_mult < 0`) shrink the rate smoothly toward `0` without ever creating an impossible negative hazard.
  3. *Proportional stacking:* Because `exp(x + y) = exp(x) * exp(y)`, two 50% inhibitors stack proportionally to 25% of baseline instead of abruptly subtracting past zero.
- **Edge case:** If a transition never happens naturally (`haz0 = 0`), this entire term stays locked at `0` no matter how high drug doses go-which is exactly why Part B is required.

##### Part B - Direct Substance-Induced Additive Pathway (`max(0, ...)`)

```text
max( 0, Sum over q of [ Add_haz(s, e1, q) * h_add_q ]
        + Sum over q < r of [ Add_int(s, e1, q, r) * h_add_q * h_add_r ] )
```

- **Why this term exists:** Some transitions never occur naturally (`haz0 = 0`), such as a cytotoxic drug directly tearing open cell membranes or triggering a specific drug-induced damage jump. Part B lets a drug create hazard directly even when `haz0 = 0`.
- **Why this math form:**
  - *Why no `exp(...)` here:* A bare `exp(0) = 1` would inject a fake hazard rate of `1` with zero drug present. Because `h_add_q` is already a saturating Hill curve in `[0, 1]`, `Add_haz * h_add_q` directly reproduces the classic pharmacology Emax law (`Add_haz` is literally the maximum kill/damage rate at saturating dose).
  - *Why `q < r` and `max(0, ...)`:* Summing over unordered pairs `q < r` counts each drug pair exactly once. `Add_int > 0` models drug synergy; `Add_int < 0` models antagonism; `max(0, ...)` prevents strong antagonism from pulling the additive rate below `0`.
- **Edge case:** When only one drug `q` is present at saturating dose (`h_add_q -> 1`), all cross-terms vanish and Part B equals `Add_haz(s, e1, q)` cleanly.

**How the parts interact:** You rarely need both parts active on every event-purely natural processes that drugs only slow down (like `reproduce`) can set `Add_haz = 0`, while purely drug-induced events have `haz0 = 0` so Part A drops out. On events like `death` or `damage_change`, both run side by side: drugs can both accelerate natural death pathways (Part A) and open independent lethal pathways (Part B). *(Note: for a deficit-drug pair in Part A, `dh_q < 0` and `dh_r > 0` make `dh_q * dh_r < 0`, so interpret the sign of `Beta_int` with that negative product in mind.)*

**Symbol Intuition Table (Shared Across Equation 7.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `haz0(s, e1)` | A | Natural drug-free event rate in healthy blood | Scales all baseline activity; if `0`, Part A disappears and only Part B can trigger the event |
| `Beta_mult(s, e1, q)` | A | How strongly substance `q` speeds up (`> 0`) or inhibits (`< 0`) natural rate `haz0` | Larger positive values amplify `haz0` exponentially; negative values throttle it toward `0`; `0` means no modulation |
| `Beta_int(s, e1, q, r)` | A | Pairwise synergy/antagonism on the natural rate when `q` and `r` act together | Non-zero bends combined effect away from simple proportional stacking; `0` means independent scaling |
| `Add_haz(s, e1, q)` | B | Maximum direct event rate induced purely by substance `q` at saturation | Directly raises peak drug-induced rate even when `haz0 = 0`; if `0`, `q` has no direct additive pathway |
| `Add_int(s, e1, q, r)` | B | Pairwise synergy (`> 0`) or antagonism (`< 0`) between direct pathways of `q` and `r` | Positive values produce supra-additive combination killing; negative values cancel part of the combined effect |

---

#### Equation 7.3: Coupling Mechanical Crowding and Immune Killing (`haz1_i`)

**Master equations:**

```text
haz1_i(s, reproduce, t) = haz1_chem_i(s, reproduce, t) * phi_crowd_i(s, t)

haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(s, cycle_change, phase_next, t) * phi_crowd_i(s, t)
                                  if (phase(s) = G0 -> G1) or (phase(s) = G1 -> S)
                                = rate2_chem_i(s, cycle_change, phase_next, t)   otherwise
haz1_i(s, cycle_change, t)      = Sum over valid phase_next of haz_cyc_sub_i(s, phase_next, t)

haz1_i(s, death, t) = haz1_chem_i(s, death, t) + haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

**High-level structure:** Chemical concentrations are not the only forces acting on a cell. Physical crowding multiplies division-entry rates downward, while active immune cells add independent parallel death clocks on top of chemical death.

##### Part A - Selective Mechanical Crowding Throttle (`phi_crowd_i`)

```text
haz1_i(s, reproduce, t)         = haz1_chem_i(s, reproduce, t) * phi_crowd_i(s, t)
haz_cyc_sub_i(s, phase_next, t) = rate2_chem_i(...) * phi_crowd_i(s, t)   for G0 -> G1 and G1 -> S
```

- **Why this term exists:** Even in a well-perfused box full of oxygen and glucose, cells cannot divide indefinitely once the box is physically packed tight (contact inhibition).
- **Why this math form:** Multiplying by `phi_crowd_i in [0, 1]` acts as a smooth mechanical brake that works *multiplicatively* with nutrients (abundance of nutrients cannot override zero physical space). Crucially, for `cycle_change`, crowding only multiplies forward growth branches (`G0 -> G1` and `G1 -> S`) while leaving exit/retirement branches (`G1 -> G0`, `G1 -> sen`) unthrottled. Building `haz1_i(s, cycle_change, t)` by summing these sub-hazards means crowding naturally redirects `G1` cells away from `S` phase and into resting `G0` quiescence.
- **Edge case:** When the box hits maximum packing (`phi_crowd_i = 0`), `reproduce`, `G0 -> G1`, and `G1 -> S` drop cleanly to `0`, while `G1 -> G0` and `G1 -> sen` remain active.

##### Part B - Additive Immune Killing Clocks (`death`)

```text
haz1_i(s, death, t) = haz1_chem_i(s, death, t) + haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

- **Why this term exists:** Endogenous T cells and engineered CAR-T cells kill tumor cells through cytotoxic granules/receptors completely separate from chemotherapy or starvation.
- **Why this math form:** In competing risks, independent causes of death (chemo/natural death, T-cell attack, CAR-T attack) act as parallel alarm clocks-so their hazard rates add directly. Adding them *before* computing `HazTot_i` ensures that higher immune killing both increases `Prob1_i(death | s)` and properly lowers the survival probability `Surv_i` of all competing events (like `reproduce`).
- **Edge case:** If no immune cells are present (or for healthy cells with `alpha_imm = alpha_CAR = 0`), both immune terms equal `0` and `haz1_i(s, death, t)` reduces to pure chemical/natural death.

**How the parts interact:** Because every modified hazard enters `HazTot_i` in Equation 7.4, crowding not only freezes cell division-it traps cells in `G0`, which indirectly protects them from `S`/`G2M`-specific chemotherapy drugs while still leaving them exposed to immune killing or non-cycle-specific agents.

**Symbol Intuition Table (Shared Across Equation 7.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `phi_crowd_i(s, t)` | A | Available physical room factor from Step 12 (`1` = empty, `0` = full) | Near `1`, division runs freely; dropping toward `0` halts `G0 -> G1`, `G1 -> S`, and mitosis |
| `haz_cyc_sub_i` | A | Individual hazard for each allowed cell-cycle branch from `phase(s)` | Controls both total `cycle_change` speed and the branching split in Stage 2 |
| `haz_death_Tcell_i` | B | Killing hazard rate from local active endogenous T cells (Step 18) | Directly boosts cell death rate and shrinks probability of surviving to divide; `0` if T cells absent or clone hidden |
| `haz_death_CAR_i` | B | Killing hazard rate from local active CAR-T cells (Step 19) | Directly boosts cell death rate on CAR-target-bearing cells; `0` if CAR-T absent or antigen lost |

---

#### Equation 7.4: Stage 1 Competing-Risks Survival Integral (`Surv_i` and `Prob1_i`)

**Master equations:**

```text
HazTot_i(s, t)         = Sum over e1 != no_change of haz1_i(s, e1, t)
Surv_i(s, t1, t)       = exp( - Integral from u = t1 to t of HazTot_i(s, u) du )
Prob1_i(e1 | s)        = Integral from t = t1 to t2 of [ haz1_i(s, e1, t) * Surv_i(s, t1, t) ] dt
Prob1_i(no_change | s) = Surv_i(s, t1, t2)
```

**Core idea:** Treat each possible macro-event (`damage_change`, `cycle_change`, `mat_change`, `mutation`, `reproduce`, `death`) as a competing random alarm clock whose ticking speed varies continuously as drug levels rise and fall inside `[t1, t2]`. Whichever clock rings first wins the step; if none rings before `t2`, the event is `no_change`.

**Why it is shaped this way:**
- **`Surv_i(s, t1, t) = exp(-Integral HazTot_i)`:** A cell stays untouched up to time `t` only if *none* of the competing clocks ring at any instant `u` between `t1` and `t`. Multiplying tiny survival chances `(1 - HazTot_i(u) du)` across every infinitesimal slice `du` gives the exact exponential of the negative cumulative hazard.
- **`haz1_i(s, e1, t) * Surv_i(s, t1, t) dt`:** This is the exact probability that the cell survives untouched all the way to time `t` (`Surv_i(s, t1, t)`), and then specifically clock `e1` rings during the tiny slice `[t, t + dt]` (`haz1_i * dt`). Integrating over `[t1, t2]` sums that chance across the whole step, capturing rapid drug spikes or wash-outs inside `[t1, t2]`.
- **Automatic normalization to `1`:** By the chain rule of calculus, `d/dt Surv_i(s, t1, t) = -HazTot_i(s, t) * Surv_i(s, t1, t)`. Therefore, summing `Prob1_i(e1 | s)` over all `e1 != no_change` integrates `-d/dt Surv_i` from `t1` to `t2`, yielding `1 - Surv_i(s, t1, t2)` identically. Adding `Prob1_i(no_change | s) = Surv_i(s, t1, t2)` guarantees the Stage 1 probabilities sum to `1` with zero approximation error.

**Extreme-case checks:**
- *When `dt` is very small (`HazTot_i * dt << 1`):* `Surv_i` stays close to `1`, so `Prob1_i(e1 | s)` is approximately `haz1_i * dt` (justifying the single-jump assumption that a cell rarely makes two jumps inside one step).
- *When one event hazard explodes (e.g., lethal chemo surge making `haz1_i(death) -> infinity`):* `Surv_i` crashes to `0` almost immediately, starving all competing events (like `reproduce`) of probability while `Prob1_i(death | s) -> 1` cleanly without ever exceeding `1`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `HazTot_i(s, t)` | Combined ticking speed of all competing state-changing clocks | Higher values shrink `Surv_i` faster (less `no_change`); if `0`, cell stays frozen (`Prob1(no_change) = 1`) |
| `Surv_i(s, t1, t)` | Probability no event has happened yet between `t1` and `t` | Acts as the "remaining untouched cell" weight inside every Stage 1 integral |
| `Prob1_i(e1 \| s)` | Exact probability that clock `e1` is the first event to ring in `[t1, t2]` | Competes for a fixed probability budget `1 - Surv_i(s, t1, t2)` with all other events |
| `dt = t2 - t1` | Length of one discrete simulation step | Must stay small (`HazTot_i * dt << 1`) so two sequential jumps in one step remain negligible |

---

#### Equation 7.5: Stage 2 & Stage 3 Decoupled Weights and Death-Mode Coupling

**Master equations:**

```text
weight2_i(e2 | s, e1, t)         = rate2_i(s, e1, e2, t) / ( Sum over e2_prime of rate2_i(s, e1, e2_prime, t) )
Prob2_i(e2 | s, e1)              = [ Integral from t1 to t2 of ( weight2_i * haz1_i * Surv_i ) dt ] / Prob1_i(e1 | s)

weight3_i(s_next | s, e1, e2, t) = rate3_i(s, e1, e2, s_next, t) / ( Sum over y of rate3_i(s, e1, e2, y, t) )
Prob3_i(s_next | s, e1, e2)      = [ Integral from t1 to t2 of ( weight3_i * weight2_i * haz1_i * Surv_i ) dt ]
                                   / ( Prob1_i(e1 | s) * Prob2_i(e2 | s, e1) )

Special coupling for e1 = death:
  w2_chem_i(mode | s, t)             = rate2_chem_i(s, death, mode, t) / R_chem_death(t)   for mode in {apoptosis, necrosis}
  rate2_i(s, death, mode, t)         = haz1_chem_i(s, death, t) * w2_chem_i(mode | s, t)
  rate2_i(s, death, immune_lysis, t) = haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

**High-level structure:** Stage 1 decides *whether* and *when* a macro-event `e1` happens. Stages 2 and 3 condition on `e1` having already occurred at some instant `t` inside `[t1, t2]`, and split that event cleanly across its valid sub-outcomes without introducing a fake second waiting-time clock.

##### Part A - Instantaneous Normalized Weights (`weight2_i`, `weight3_i`)

```text
weight2_i(e2 | s, e1, t) = rate2_i(s, e1, e2, t) / ( Sum over e2_prime of rate2_i(s, e1, e2_prime, t) )
```

- **Why this term exists:** You cannot reuse a survival integral (`1 - exp(-Integral rate2)`) in Stage 2 or Stage 3-doing so would leave unused survival probability (`S > 0`) as if a dividing cell could fail to pick daughter types. Once `e1` happens at time `t`, the sub-outcome choice is instantaneous.
- **Why this math form:** Dividing each outcome's positive rate by the sum of all valid outcome rates at time `t` forces `weight2_i` (and similarly `weight3_i`) to sum to `1` identically at every instant `t`, while keeping Stage 2/3 parameters cleanly decoupled from Stage 1's total speed `haz1_i`.
- **Edge case:** If only one outcome `e2` is valid, `weight2_i = 1` automatically (no draw needed).

##### Part B - Time-Averaged Conditional Probabilities and Exact Cancellation (`Prob2_i`, `Prob3_i`)

```text
Prob2_i(e2 | s, e1) = [ Integral from t1 to t2 of ( weight2_i(t) * haz1_i(t) * Surv_i(t1, t) ) dt ] / Prob1_i(e1 | s)
```

- **Why this term exists:** Drug concentrations can change rapidly inside `[t1, t2]` (for example, right after an IV bolus), meaning `weight2_i(t)` at the start of the step can differ from `weight2_i(t)` at the end of the step.
- **Why this math form:** The quantity `[haz1_i(t) * Surv_i(t1, t)] / Prob1_i(e1 | s)` is the exact conditional probability density of *when* event `e1` happened inside `[t1, t2]`. Integrating `weight2_i(t)` against that density computes the exact conditional average of the branching split-and when you multiply `Prob1_i * Prob2_i * Prob3_i`, every denominator cancels algebraically to recover the exact continuous-time jump integral `Trans_i(s, s_next)`.
- **Edge case:** Whenever `Prob1_i(e1 | s) = 0` (forbidden event, such as `reproduce` outside `G2M`), the zero-probability guard skips the division and sets `Trans_i = 0` directly.

##### Part C - Coupling Stage 2 Death Modes to Immune Killing

```text
rate2_i(s, death, mode, t)         = haz1_chem_i(s, death, t) * w2_chem_i(mode | s, t)   (apoptosis, necrosis)
rate2_i(s, death, immune_lysis, t) = haz_death_Tcell_i(s, t) + haz_death_CAR_i(s, t)
```

- **Why this term exists:** If Stage 2 picked `immune_lysis` using a separate chemical rate table, a box with zero T cells and zero CAR-T cells could still randomly assign cells to `immune_lysis`, and heavy CAR-T killing would not route deaths into `immune_lysis`.
- **Why this math form:** Scaling `apoptosis` and `necrosis` so their sum equals `haz1_chem_i(s, death, t)` while setting `immune_lysis` directly to `haz_death_Tcell_i + haz_death_CAR_i` guarantees the Stage 2 rates sum identically to `haz1_i(s, death, t)`. The fraction of deaths assigned to `immune_lysis` at instant `t` is literally the exact fraction of the total death hazard caused by immune cells.
- **Edge case:** When `haz_death_Tcell_i = haz_death_CAR_i = 0`, `weight2_i(immune_lysis) = 0` and `Prob2_i(immune_lysis | s, death) = 0` strictly.

**How the parts interact:** Together, Parts A, B, and C guarantee three properties at once: Stage 1, 2, and 3 probabilities each sum to `1` with zero leftover mass; parameters stay modular across stages; and multiplying the three stages reproduces exact continuous-time competing-risks dynamics with zero approximation gap between the factored and flat forms.

**Symbol Intuition Table (Shared Across Equation 7.5)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rate2_i` | A | Unnormalized relative preference for each Stage 2 branch at time `t` | Raising one branch's rate pulls Stage 2 conditional probability away from competing branches; `0` forbids that branch |
| `rate3_i` | A | Unnormalized relative preference for each Stage 3 branch at time `t` (`mutation` and `reproduce`) | Raising one branch's rate pulls Stage 3 conditional probability away from competing branches; `0` forbids that branch |
| `weight2_i` | A, B | Instantaneous Stage 2 conditional branching probability at exact event time `t` | Always sums to `1` across valid Stage 2 outcomes at every `t`; multiplying by `haz1_i` gives the exact Stage 2 sub-hazard |
| `weight3_i` | A, B | Instantaneous Stage 3 conditional branching probability at exact event time `t` | Always sums to `1` across valid Stage 3 outcomes at every `t`; multiplying by `haz1_i * weight2_i` gives the exact full sub-transition hazard |
| `Prob2_i` | B | Step-averaged Stage 2 conditional probability over `[t1, t2]` | Denominator cancels cleanly when multiplied by `Prob1_i` |
| `Prob3_i` | B | Step-averaged Stage 3 conditional probability over `[t1, t2]` | Denominator cancels cleanly when multiplied by `Prob1_i * Prob2_i` to form `Trans_i(s, s_next)` |
| `w2_chem_i(mode \| s, t)` | C | Split of non-immune deaths between neat `apoptosis` and messy `necrosis` | Higher necrosis share increases debris water release (Step 11), `Prod_lysis` (Step 17), and immune priming (Step 18) |
| `R_chem_death(t)` | C | Sum of chemical `apoptosis` and `necrosis` rates | Normalizes `w2_chem_i`; guarded so `0 / 0` never occurs if chemical death is zero |

---

### Intuition for Step 8: Fast Cell Counting with Multinomial Draws

*[<- Back to Step 8 Equations](#step-8-fast-cell-counting-with-multinomial-draws)*

---

#### Equation 8.1: Individual-to-Population Multinomial Aggregation (`Ind_i`, `Count_i`)

```text
Ind_i(s, c_idx) ~ Multinomial( 1, (Trans_i(s, y) : y in Set_total) )

Count_i(s, :)   = Sum over c_idx = 1 to N_i,s(t1) of Ind_i(s, c_idx)
                ~ Multinomial( N_i,s(t1), (Trans_i(s, y) : y in Set_total) )
```

**Core idea:** Because every cell inside the same well-mixed box `i` and same discrete state `s` shares the exact same transition probability vector `Trans_i(s, :)` over `[t1, t2]`, summing millions of independent single-cell rolls collapses with **zero approximation error** into one single Multinomial draw per state `s`.

**Why it is shaped this way:**
- **Exact distribution equivalence (not a mean-field shortcut):** A single cell rolling a weighted die with probabilities `Trans_i(s, :)` is a 1-trial Multinomial draw (`Ind_i(s, c_idx)`). By a fundamental property of probability theory, the sum of `N_i,s(t1)` independent, identically distributed 1-trial Multinomial vectors is **identically distributed** as one `N_i,s(t1)`-trial Multinomial vector `Count_i(s, :)`. You get the exact stochastic physics of an agent-based model at the computational cost of a compartmental model.
- **Why cells are conditionally independent during `[t1, t2]`:** In Step 21, drug concentrations `C_q(u, i)`, mechanical crowding `phi_crowd_i(s, t)`, and immune pools are already fixed for the step `[t1, t2]` before Step 8 runs. Conditioned on those trajectories, cells do not interact with each other's random rolls inside that tiny slice `dt`, making `Count_i(s, :)` mutually independent across both individual cells `c_idx` and distinct starting states `s in Set_live`.
- **Automatic conservation of starting cells:** Because a Multinomial draw distributes exactly `N_i,s(t1)` trials across `Set_total`, `Sum over s_next in Set_total of Count_i(s, s_next) = N_i,s(t1)` holds identically - every cell is accounted for (stayed, changed state, divided, or died) with zero lost or negative counts.

**Extreme-case checks:**
- *Rare resistant clone (`N_i,s(t1) = 1` or `5` cells):* Preserves full discrete single-cell randomness (including stochastic extinction - a lone resistant mutant can genuinely die out instead of decaying to `0.004` cells).
- *Massive sensitive population (`N_i,s(t1) = 10^7` cells):* Takes virtually the exact same CPU time as `N_i,s(t1) = 5` cells, instead of running 10 million separate random draws.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `Ind_i(s, c_idx)` | One-hot outcome vector (`1` in chosen slot, `0` elsewhere) for individual cell `c_idx` | Conceptual building block; summing across `c_idx` eliminates tracking individual cell IDs |
| `N_i,s(t1)` | Starting integer count of live state `s` cells in box `i` at `t1` | Scales total trials in one draw; if `0`, skip draw (`Count_i(s, :) = 0` identically) |
| `Trans_i(s, y)` | Full 3-stage transition probability from `s` to outcome `y in Set_total` (Step 7) | Determines expected share of `N_i,s(t1)` landing in each outcome `y`; sums to `1` over `Set_total` |
| `Count_i(s, s_next)` | Integer count of state `s` cells executing transition `s -> s_next` during `[t1, t2]` | Strictly non-negative integers summing back to `N_i,s(t1)` across all `s_next in Set_total` |

---

#### Equation 8.2: Transition Reward Function and Local State Count Update (`rew`, `N_i,s_target_local`)

**Master equations:**

```text
rew(s -> s_next, s_target) =
  1   if s_next in Set_live and s_next = s_target
  2   if s_next = (s_d1, s_d2) in Set_tuple and s_d1 = s_target and s_d2 = s_target
  1   if s_next = (s_d1, s_d2) in Set_tuple and exactly one of s_d1, s_d2 equals s_target
  0   otherwise (including all death outcomes)

N_i,s_target_local(t2) = Sum over s in Set_live of Sum over s_next in Set_total of
                         [ rew(s -> s_next, s_target) * Count_i(s, s_next) ]
```

**High-level structure:** Translate every possible transition outcome - staying, changing state, dying, or splitting into two correlated daughters - into an exact integer headcount contribution (`0`, `1`, or `2`) toward each target state `s_target` (Part A), then sum across all source states to build the post-Markov box population (Part B).

##### Part A - The `{0, 1, 2}` Branching Reward Function (`rew`)

```text
rew(s -> s_next, s_target) in {0, 1, 2}
```

- **Why this term exists:** Standard Markov chains conserve total population (`1` cell in -> `1` cell out), so they cannot directly represent cell division (`1` parent -> `2` daughters) or cell death (`1` live cell -> `0` live cells). Because `Set_total` combines single live states, death states, and daughter pairs `(s_d1, s_d2)` inside one outcome space, we need a clean rule mapping any outcome `s_next` to how many live `s_target` cells it produces.
- **Why this math form:**
  - *`rew = 0` for `Set_death`:* Removes dead cells cleanly from the live integer population so they are never simulated again in future Markov steps.
  - *`rew = 1` for single live transitions:* Covers both `no_change` (`s_next = s = s_target`) and state shifts (`damage_change`, `cycle_change`, `mat_change`, `mutation`).
  - *`rew = 2` vs. `1` for `Set_tuple`:* Handles **symmetric division** (`(s_target, s_target)` adds `2` cells to `s_target`) and **asymmetric division or single-daughter mutation** (`(s_target, s_other)` adds `1` cell to `s_target` and `1` cell to `s_other`) with one unified lookup.
- **Edge case:** Notice that summing `rew(s -> s_next, s_target)` over *all* live states `s_target in Set_live` always equals `0` (death), `1` (single live transition), or `2` (division) - exact branching-process headcount accounting.

##### Part B - Double-Summed Local Count Update (`N_i,s_target_local`)

```text
N_i,s_target_local(t2) = Sum over s in Set_live of Sum over s_next in Set_total of
                         [ rew(s -> s_next, s_target) * Count_i(s, s_next) ]
```

- **Why this term exists:** A single target state `s_target` (for example, `G1` stem-like cells) can simultaneously receive cells that stayed in `s_target`, cells that repaired DNA from a higher `dmg_DNA` state, cells that entered `G1` from `G0`, and brand-new daughter cells born from dividing `G2M` parents.
- **Why this math form:** Summing `rew * Count_i` over all starting states `s` and outcomes `s_next` collects every pathway into `s_target` in one exact linear expression - guaranteeing `N_i,s_target_local(t2)` is always a non-negative integer, and setting up the exact linear mean and variance formulas in Equation 8.3. The `_local` tag marks this as the count *after* local biology (Step 21 Step 2) and *before* spatial neighbor migration (Step 21 Step 3).
- **Edge case:** If every cell in box `i` dies (`Count_i` puts all mass on `Set_death`), `rew = 0` everywhere and `N_i,s_target_local(t2) = 0` for all `s_target`.

**How the parts interact:** Together, `rew` and the double sum turn a multi-type branching process (with coupled asymmetric divisions, mutations, and death modes) into a simple matrix-vector dot product over sparse Multinomial counts.

**Symbol Intuition Table (Shared Across Equation 8.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rew(s -> s_next, s_target)` | A, B | Number of live `s_target` cells created by one `s -> s_next` jump | `0` = death/unrelated; `1` = stay, shift, or 1 matching daughter; `2` = symmetric division into two `s_target` |
| (`s_d1`, `s_d2`) | A | Pair of daughter cell states produced jointly by `reproduce` | Can match (`rew = 2`) or differ (`rew = 1` for each distinct daughter state) |
| `N_i,s_target_local(t2)` | B | Updated integer count of state `s_target` in box `i` before migration | Feeds directly into Step 11.3 swelling cap and Eq. 12.4 Binomial migration draw |

---

#### Equation 8.3: Exact Closed-Form Conditional Mean and Variance (`E[...]`, `Var[...]`)

**Master equations:**

```text
E_s_target(s) = Sum over s_next in Set_total of [ rew(s -> s_next, s_target) * Trans_i(s, s_next) ]

E[ N_i,s_target_local(t2) | t1 ] = Sum over s in Set_live of [ N_i,s(t1) * E_s_target(s) ]

Var[ N_i,s_target_local(t2) | t1 ] =
    Sum over s in Set_live of
    [ N_i,s(t1) * ( Sum over s_next in Set_total of [ rew(s -> s_next, s_target)^2 * Trans_i(s, s_next) ] - E_s_target(s)^2 ) ]
```

**High-level structure:** Because `N_i,s_target_local(t2)` is a sum of independent single-cell outputs, both its exact expected value (Part A) and its exact one-step stochastic variance (Part B) are closed-form formulas with zero Monte Carlo sampling required.

##### Part A - Single-Cell Expected Yield (`E_s_target(s)`) and Mean-Field Update

```text
E_s_target(s)                    = Sum over s_next in Set_total of [ rew(s -> s_next, s_target) * Trans_i(s, s_next) ]
E[ N_i,s_target_local(t2) | t1 ] = Sum over s in Set_live of [ N_i,s(t1) * E_s_target(s) ]
```

- **Why this term exists:** While stochastic draws are essential for capturing rare mutant emergence and extinction, parameter fitting, sensitivity analysis, and the planned reduced mathematical core need a fast, noise-free deterministic trajectory (`E[N | t1]`).
- **Why this math form:** By linearity of expectation, the average output of `N_i,s(t1)` cells in state `s` is simply `N_i,s(t1)` times the expected yield `E_s_target(s) in [0, 2]` of one cell starting in `s`. Summing over all source states `s` gives the exact conditional mean without needing to average thousands of random runs.
- **Edge case:** If state `s` is a dividing `G2M` state with `Trans_i(s, (s_G1, s_G1)) = 1`, then `E_s_G1(s) = 2` (exact doubling); if death has probability `1`, `E_s_target(s) = 0`.

##### Part B - Exact Branching Conditional Variance (`Var[N_i,s_target_local(t2) | t1]`)

```text
Var[ N_i,s_target_local(t2) | t1 ] =
    Sum over s in Set_live of
    [ N_i,s(t1) * ( Sum over s_next in Set_total of [ rew(s -> s_next, s_target)^2 * Trans_i(s, s_next) ] - E_s_target(s)^2 ) ]
```

- **Why this term exists:** Quantifies the exact one-step demographic noise of the box - telling you when random fluctuations matter (small counts, rare resistant clones) versus when the deterministic mean-field trajectory is already tight (large counts), and providing exact moment equations for future Bayesian filtering / error bounds.
- **Why this math form:**
  - *Single-cell variance `E[Y^2] - E[Y]^2`:* For one cell starting in `s`, let `Y = rew(s -> X, s_target)` be its random contribution to `s_target`. Its second moment is `E[Y^2] = Sum rew^2 * Trans_i`, so its variance is `Sum rew^2 * Trans_i - E_s_target(s)^2`.
  - *Why `rew^2` is needed (not just `p(1 - p)`):* Because symmetric division has `rew = 2`, it enters the second moment as `rew^2 = 4` - contributing **larger variance per event** than a standard `0/1` Bernoulli transition (`rew = 1`, `rew^2 = 1`), since one cell splitting adds two daughters at once.
  - *Simple sum across `s` and `N_i,s(t1)`:* Conditional on `t1`, all `N_i,s(t1)` cells in state `s` and all distinct starting states `s` jump independently, so every cross-covariance is identically `0` and variances add directly.
- **Edge case:** Notice the coefficient of variation (`sqrt(Var) / Mean`) scales as `1 / sqrt(N_i,s)`. For `N = 10^6` cells, relative noise is `~0.1%` (mean-field is nearly exact); for `N = 4` resistant cells, relative noise is `~50%` (stochastic Multinomial draws are indispensable).

**How the parts interact:** Having both the stochastic draw (Eq. 8.1–8.2) and the exact closed-form first two moments (Eq. 8.3) lets the same model seamlessly run fast deterministic sweeps during optimization/calibration and full stochastic ensembles when measuring clinical relapse probabilities.

**Symbol Intuition Table (Shared Across Equation 8.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `E_s_target(s)` | A, B | Expected number of `s_target` cells produced by 1 cell starting in `s` (`[0, 2]`) | `> 1` means net expansion from `s` into `s_target`; `0` means `s` cannot reach `s_target` in one step |
| `rew(...)^2` | B | Squared branching yield (`{0, 1, 4}`) entering exact single-cell variance | `4` for symmetric division captures the extra demographic noise of producing 2 daughters simultaneously |
| `E[ N_i,s_target_local \| t1 ]` | A | Exact one-step deterministic (mean-field) prediction given start-of-step state | Matches average of infinite stochastic realizations; used for fast deterministic inference |
| `Var[ N_i,s_target_local \| t1 ]` | B | Exact one-step demographic variance around the mean | Scales linearly with `N_i,s(t1)` (so relative noise shrinks as `1 / sqrt(N)`); `0` only if transitions are deterministic (`Trans in {0, 1}`) |

---

#### Equation 8.4: Separating True Deaths from Dividing Parents and Exact Population Balance (`TrueDeath_i,s`, `DivParent_i,s`, `Birth_i,s`, `In_i,s`, `Out_i,s`)

**Master equations:**

```text
TrueDeath_i,s(t2, mode) = Count_i(s, (death, mode))
DivParent_i,s(t2)       = Sum over y in Set_tuple of Count_i(s, y)

Birth_i,s(t2)           = Sum over s_src in Set_live of Sum over y in Set_tuple of [ rew(s_src -> y, s) * Count_i(s_src, y) ]
Death_out_i,s(t2)       = ( Sum over mode of TrueDeath_i,s(t2, mode) ) + DivParent_i,s(t2)
In_i,s(t2)              = Sum over s_src in Set_live with s_src != s of Count_i(s_src, s)
Out_i,s(t2)             = Sum over s_dst in Set_live with s_dst != s of Count_i(s, s_dst)

Exact local population balance identity:
N_i,s_local(t2)         = N_i,s(t1) + Birth_i,s(t2) - Death_out_i,s(t2) + In_i,s(t2) - Out_i,s(t2)
```

**High-level structure:** Partition every transition out of state `s` into clean biological roles so dividing parents are never mistaken for dead carcasses (Part A), while guaranteeing that all births, deaths, and state-to-state flows obey an exact integer conservation ledger (Part B).

##### Part A - Strictly Separating `TrueDeath_i,s` from `DivParent_i,s`

```text
TrueDeath_i,s(t2, mode) = Count_i(s, (death, mode))
DivParent_i,s(t2)       = Sum over y in Set_tuple of Count_i(s, y)
Death_out_i,s(t2)       = ( Sum over mode of TrueDeath_i,s(t2, mode) ) + DivParent_i,s(t2)
```

- **Why this term exists:** When a `G2M` parent cell divides into two `G1` daughters, the parent vanishes from its `G2M` state count (`Death_out_i,s` goes up by `1`) - just like a cell that died. If downstream equations used raw state-exit counts (`Death_out_i,s`), every single cell division would falsely create dead debris (`VolDead_inflow_i`), dump intracellular lysis toxins (`Prod_lysis`), and fire fake tumor antigen alarms (`Ag_tot`)!
- **Why this math form:** Splitting `Death_out_i,s` explicitly into two disjoint pieces routes each piece to its exact physical destination:
  - `TrueDeath_i,s(t2, mode)` (tagged by `apoptosis`, `necrosis`, or `immune_lysis`) feeds **only** dead debris & death water release (Eq. 11.5), lysis/DAMP release (Eq. 17.3), and systemic antigen priming (Eq. 18.1).
  - `DivParent_i,s(t2)` pairs exclusively with `Birth_i,s(t2)` in Eq. 11.4 (`Birth_i,s - DivParent_i,s`) so mitosis draws free water only for the *net* new volume (`2 daughters - 1 parent = +1 cell`).
- **Edge case:** For non-dividing phases (`G0`, `G1`, `S`, `sen`), `DivParent_i,s = 0` identically, so `Death_out_i,s` equals total true deaths cleanly.

##### Part B - Births, State-to-State Flows, and Exact Balance Identity

```text
Birth_i,s(t2)   = Sum over s_src in Set_live of Sum over y in Set_tuple of [ rew(s_src -> y, s) * Count_i(s_src, y) ]
In_i,s(t2)      = Sum over s_src in Set_live with s_src != s of Count_i(s_src, s)
Out_i,s(t2)     = Sum over s_dst in Set_live with s_dst != s of Count_i(s, s_dst)

N_i,s_local(t2) = N_i,s(t1) + Birth_i,s(t2) - Death_out_i,s(t2) + In_i,s(t2) - Out_i,s(t2)
```

- **Why this term exists:** Gives a transparent birth-death-flow accounting ledger for every state `s` (useful for auditing cell-cycle turnover, mutation inflow, and total population change without losing track of where cells came from).
- **Why this math form:**
  - *Disjoint partitions:* `In_i,s` and `Out_i,s` strictly exclude `s_src = s` (`no_change`) and `Set_tuple` (`Birth` / `DivParent`), so no transition is ever counted in two buckets.
  - *Algebraic proof of exact balance:* Because `Count_i(s, :)` partitions `N_i,s(t1)` across staying (`Count_i(s, s)`), shifting to another live state (`Out_i,s`), truly dying (`Sum_mode TrueDeath_i,s`), and dividing (`DivParent_i,s`), we have `N_i,s(t1) - Death_out_i,s - Out_i,s = Count_i(s, s)` identically. Adding `In_i,s` (arrivals from other live states) and `Birth_i,s` (new daughters born into `s`) yields `Count_i(s, s) + In_i,s + Birth_i,s = N_i,s_local(t2)` with zero discrepancy.
- **Edge case:** Summing the balance identity across *all* live states `s in Set_live` cancels `Sum_s In_i,s = Sum_s Out_i,s` identically (internal state shifts never change total live headcount), leaving exact total box change: `N_tot_i_local(t2) - N_tot_i(t1) = Sum_s (Birth_i,s - DivParent_i,s) - Sum_{s, mode} TrueDeath_i,s(mode) = (Total divisions) - (Total true deaths)`.

**How the parts interact:** Part A protects the physical, chemical, and immune layers from confusing mitosis with death, while Part B guarantees that local Markov updates conserve every single integer cell across births, deaths, and state transitions before Step 12 moves cells across 3D faces.

**Symbol Intuition Table (Shared Across Equation 8.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `TrueDeath_i,s(t2, mode)` | A | Integer count of cells that genuinely died via pathway `mode` | Feeds Eq. 11.5 debris/water, Eq. 17.3 `Prod_lysis`, and Eq. 18.1 `Ag_tot`; never includes dividing parents |
| `DivParent_i,s(t2)` | A | Integer count of `G2M` parent cells replaced by daughter pairs | Subtracted from `Birth_i,s` in Eq. 11.4 so mitosis draws water only for the 1 net new cell created per division |
| `Birth_i,s(t2)` | B | Integer count of new daughter cells entering state `s` from divisions | Drives tumor growth and new mitotic mutant generation; `0` for states that cannot be born directly (e.g., `S`, `G2M`, `sen`) |
| `Death_out_i,s(t2)` | A, B | Combined removal from state `s` (`TrueDeath + DivParent`) | Used strictly for state-count bookkeeping - never passed directly into debris or immune equations |
| `In_i,s(t2)` | B | Pure non-dividing, non-lethal state-to-state flow entering state `s` from other live states | Shifts live population into state `s` without changing total cell count `N_tot_i` (`Sum In = Sum Out` across `Set_live`) |
| `Out_i,s(t2)` | B | Pure non-dividing, non-lethal state-to-state flow leaving state `s` to other live states | Shifts live population out of state `s` without changing total cell count `N_tot_i` (`Sum Out = Sum In` across `Set_live`) |

---

### Intuition for Step 9: Drug and Substance Transport (PK)

*[<- Back to Step 9 Equations](#step-9-drug-and-substance-transport-pk)*

---

#### Equation 9.1: Geometry-Consistent Diffusive Transfer Rate, Detailed Balance, and Capillary Exchange

**Master equations:**

```text
Amt_q(t, comp) = C_q(t, comp) * AV_q(comp)
AV_q(i)        = K_part_q(i) * V_geom_i
D_eff_q_ij     = ( 2 * D_eff_q_i * D_eff_q_j ) / ( D_eff_q_i + D_eff_q_j )
k_diff_q(i, j) = ( D_eff_q_ij * Area_ij / d_ij ) / AV_q(i)     for j in Nbr_i(t)

Detailed balance:
k_diff_q(i, j) * AV_q(i) = D_eff_q_ij * Area_ij / d_ij = k_diff_q(j, i) * AV_q(j)

Well-perfused central pool (Set_Nc \ Set_loc_q):
C_q(t, i)  = C_q(t, c) = C_q(t, c_non)
AV_q(c)    = AV_q(c_non) + Sum over i in Set_Nc \ Set_loc_q of AV_q(i)
Amt_q(t,c) = Amt_q(t, c_non) + Sum over i in Set_Nc \ Set_loc_q of Amt_q(t, i)
```

**High-level structure:** Convert physical 3D box geometry (`V_geom_i`, `Area_ij`, `d_ij`) and tissue transport properties (`K_part_q`, `D_eff_q`, `k_vasc_q`) into compartmental PK rate constants that automatically obey Fick's law of diffusion and exact mass conservation even when coarse and finely split octree boxes sit side by side.

##### Part A - Apparent Volume and Tissue Partitioning (`AV_q(i)`)

```text
Amt_q(t, comp) = C_q(t, comp) * AV_q(comp)
AV_q(i)        = K_part_q(i) * V_geom_i
```

- **Why this term exists:** Different substances occupy different fractions of tissue space. A water-soluble extracellular drug can only dissolve in the interstitial water fraction (`K_part_q ~ 0.2-0.4`), while a lipophilic drug that binds intracellular lipids or proteins can accumulate far more mass per unit volume than blood plasma (`K_part_q > 1`).
- **Why this math form:** Tracking total mass `Amt_q` (instead of concentration `C_q` directly) in the ODEs guarantees conservation when volumes differ across boxes or split/merge in Step 14. Scaling `AV_q(i)` linearly with fixed box volume `V_geom_i` keeps `AV_q(i)` constant between scans, divides cleanly by `8` on a 1-to-8 split, and sums exactly on an 8-to-1 merge.
- **Edge case:** Under the optional dynamic `AV_q(i, t)` extension, holding `Amt_q(t, i)` fixed and recomputing `C_q = Amt_q / AV_q` ensures swelling or shrinking fluid space changes local concentration realistically without silently creating or destroying drug molecules.

##### Part B - Harmonic Mean Face Diffusivity (`D_eff_q_ij`)

```text
D_eff_q_ij = ( 2 * D_eff_q_i * D_eff_q_j ) / ( D_eff_q_i + D_eff_q_j )
```

- **Why this term exists:** Neighboring boxes `i` and `j` can have very different tissue densities (for example, loose healthy margin bordering a dense fibrotic tumor rim), so we need one effective diffusivity across their shared face.
- **Why this math form:** A molecule crossing from the center of box `i` to the center of box `j` travels through two resistances in *series* (half of box `i`, then half of box `j`). Resistances in series add, so conductances (`D_eff_q`) combine via the **harmonic mean**, not a simple arithmetic average. It is also strictly symmetric (`D_eff_q_ij = D_eff_q_ji`).
- **Edge case:** If box `j` is an impenetrable barrier (`D_eff_q_j -> 0`), a naive arithmetic average would still let `0.5 * D_eff_q_i` leak through, whereas the harmonic mean cleanly forces `D_eff_q_ij -> 0` (zero flux across a wall).

##### Part C - Shared-Face Rate Constant & Automatic Detailed Balance (`k_diff_q(i, j)`)

```text
k_diff_q(i, j) = ( D_eff_q_ij * Area_ij / d_ij ) / AV_q(i)
```

- **Why this term exists:** This links classical finite-volume 3D diffusion directly to first-order compartmental PK transfer rates (`rate * Amt_q`).
- **Why this math form:**
  - *`Area_ij / d_ij`:* Larger shared window area `Area_ij` lets more molecules cross per unit time; larger center-to-center distance `d_ij` flattens the concentration gradient and slows transfer.
  - *Dividing by `AV_q(i)`:* Because the ODE multiplies `k_diff_q(i, j)` by `Amt_q(t, i) = C_q(t, i) * AV_q(i)`, dividing by `AV_q(i)` cancels it out so the actual diffusive flux becomes `(D_eff_q_ij * Area_ij / d_ij) * (C_q(t, i) - C_q(t, j))` - exact Fick's law.
  - *Automatic detailed balance:* Multiplying by `AV_q(i)` gives `D_eff_q_ij * Area_ij / d_ij`, which is symmetric in `i` and `j`. Therefore, `k_diff_q(i, j) * AV_q(i) = k_diff_q(j, i) * AV_q(j)` holds automatically even when a large coarse box borders a tiny split sub-box.
- **Edge case:** When two neighbor boxes reach equal concentration (`C_q(t, i) = C_q(t, j)`), forward flux `k_diff_q(i, j) * Amt_q(i)` and reverse flux `k_diff_q(j, i) * Amt_q(j)` cancel to exactly `0`, even if `V_geom_i != V_geom_j`.

##### Part D - Separate Capillary Exchange (`k_vasc_q`) & Well-Perfused Pool (`Set_Nc`)

```text
k_vasc_q(i) = direct capillary blood-to-box exchange rate constant (1 / time)
C_q(t, i)   = C_q(t, c) = C_q(t, c_non)   for all i in Set_Nc \ Set_loc_q
```

- **Why this term exists:** Molecules enter a box via two physically distinct routes: diffusing across box faces from neighbors (`k_diff_q(i, j)`, which depends on face geometry `Area_ij / d_ij`), and crossing local capillary walls directly from blood (`k_vasc_q(i)`, which is a local microvascular property independent of box size). Meanwhile, well-perfused boxes (`Set_Nc`) equilibrate so fast with arterial blood that solving separate ODEs for them wastes compute.
- **Why this math form:** Separating `k_vasc_q(i)` as an intensive rate (`1 / time`) ensures capillary exchange does not warp when boxes split or merge in Step 14, while lumping `Set_Nc \ Set_loc_q` into the single central pool `c` reduces thousands of stiff well-perfused ODEs into one equation.
- **Edge case:** If a box is inside a direct needle injection depot (`i in Set_loc_q`), it is temporarily pulled out of `Set_Nc \ Set_loc_q` (subtracting its `AV_q(i)` from `AV_q(c)`) so the uniform-blood shortcut does not instantly dilute the local needle dose across the whole body.

**How the parts interact:** Together, Parts A–D turn the adaptive 3D octree mesh into an exact finite-volume mass-conserving PK network: `Set_Nc` supplies fast blood equilibration, `k_diff_q` drives geometry-consistent 3D diffusion across mixed box sizes, and `k_vasc_q` handles local capillary leakage and washout without conflating surface diffusion with vascular exchange.

**Symbol Intuition Table (Shared Across Equation 9.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `AV_q(comp)` | A, C, D | Effective storage volume of substance `q` in compartment `comp` | Larger `AV_q` holds more drug mass at the same plasma-equivalent concentration `C_q` |
| `K_part_q(i)` | A | Tissue-to-plasma affinity / accessible volume fraction of box `i` | Higher values mean tissue acts like a sponge soaking up more drug mass per unit `V_geom_i` |
| `D_eff_q_i` | B | Effective mobility (diffusivity) of substance `q` inside box `i` (lower for bulky antibodies) | Higher values speed up local transport; if `0` on either side of a face, harmonic mean `D_eff_q_ij = 0` |
| `D_eff_q_ij` | B, C | Harmonic-mean effective diffusivity of substance `q` across shared face `(i, j)` | Dominated by the denser/slower side of the face; higher values speed up face transfer; `0` blocks diffusion completely |
| `Area_ij` | C | Shared face window area between neighbor boxes `i` and `j` | Bigger `Area_ij` lets more molecules cross per unit time, speeding up face equilibration linearly |
| `d_ij` | C | Center-to-center distance between neighbor boxes `i` and `j` | Larger `d_ij` flattens the concentration gradient and slows diffusive equilibration inversely |
| `k_diff_q(i, j)` | C | First-order face-diffusion rate constant leaving box `i` toward `j` | Automatically scales inversely with `AV_q(i)` so unequal-sized boxes still reach equal `C_q` |
| `k_vasc_q(i)` | D | Local capillary wall exchange speed between blood `c` and box `i` | High in `Set_Nc`, low/near `0` in hypoxic `Set_Np`; if `0`, box relies purely on neighbor diffusion |

---

#### Equation 9.2: Upwind Convective Solute Transport (Interstitial Fluid Drug Drag)

**Master equations:**

```text
Conv_nbr_q(t, i) = rf_q * Sum over j in Nbr_i(t) of [ Q_fl_j_to_i * C_q(t, j) - Q_fl_i_to_j * C_q(t, i) ]

Conv_vl_q(t, i)  = rf_vasc_q * ( Q_vasc_in_i * C_q_blood - beta_fl_i * Q_vasc_out_i * C_q(t, i) )
                 - rf_q * Q_lymph_eff_i * C_q(t, i)
```

**High-level structure:** `Convective solute inflow = (Part A: Molecules swept across neighbor faces by Darcy fluid flow) + (Part B: Molecules carried in/out across blood vessels and flushed out through lymphatics)`.

##### Part A - Upwind Neighbor-to-Neighbor Fluid Drag (`Conv_nbr_q`)

```text
Conv_nbr_q(t, i) = rf_q * Sum over j in Nbr_i(t) of [ Q_fl_j_to_i * C_q(t, j) - Q_fl_i_to_j * C_q(t, i) ]
```

- **Why this term exists:** Solid tumors build high internal fluid pressure (`P_fluid_i` in Step 13), pushing interstitial water outward toward the tumor rim. Molecules dissolved in that water get physically swept outward against inward diffusion - a major reason large antibodies struggle to penetrate solid tumors.
- **Why this math form:**
  - *Upwind concentration:* Fluid moving from `j -> i` (`Q_fl_j_to_i >= 0`) carries the *origin* box's concentration `C_q(t, j)`, while fluid leaving `i -> j` (`Q_fl_i_to_j >= 0`) carries `C_q(t, i)`. Because outflow only drains using `C_q(t, i)`, concentration can never be driven negative (unlike central-difference averaging), and the flux leaving `i` equals the exact flux entering `j`.
  - *Retardation factor `rf_q in [0, 1]`:* Small freely dissolved drugs ride along with water (`rf_q ~ 1`), whereas bulky antibodies or matrix-bound drugs snag on ECM fibers (`rf_q < 1`).
- **Edge case:** Setting `rf_q = 0` turns off convective tissue drag completely and reverts to pure diffusion; when pressures match (`Q_fl_i_to_j = Q_fl_j_to_i = 0`), `Conv_nbr_q = 0`.

##### Part B - Upwind Transvascular Filtration and Lymphatic Washout (`Conv_vl_q`)

```text
Conv_vl_q(t, i) = rf_vasc_q * ( Q_vasc_in_i * C_q_blood - beta_fl_i * Q_vasc_out_i * C_q(t, i) )
                - rf_q * Q_lymph_eff_i * C_q(t, i)
```

- **Why this term exists:** Water filtering out of leaky capillaries carries dissolved blood drugs into the tumor, while water reabsorbed into capillaries or drained by one-way lymphatic vessels flushes drugs out of the tissue.
- **Why this math form:** Each non-negative directed fluid stream multiplies its upwind concentration: vascular inflow `Q_vasc_in_i` brings in blood concentration `C_q_blood` (`C_q(t, c)` for Categories 1–2, `C_homeo_q` for Category 3), while limited vascular outflow `beta_fl_i * Q_vasc_out_i` and one-way lymphatic drainage `Q_lymph_eff_i` carry away local concentration `C_q(t, i)`. Using a separate transvascular sieving factor `rf_vasc_q` (`1` minus the Staverman reflection coefficient) reflects the fact that capillary vessel walls filter large proteins much more tightly than open interstitial tissue does.
- **Edge case:** Inside a tumor core with crushed lymphatics (`Q_lymph_eff_i = 0`) and fluid pressure near capillary pressure (`Q_vasc_in_i -> 0`), convective blood delivery stalls automatically - reproducing real tumor vascular resistance.

**How the parts interact:** Because `C_q(t, i) = Amt_q(t, i) / AV_q(i)` and the Step 13 fluid fluxes are held quasi-static over `[t, t + dt]`, adding `Conv_nbr_q + Conv_vl_q` keeps the entire PK ODE system strictly linear in `Amt_q` while coupling fluid mechanics directly to drug delivery.

**Symbol Intuition Table (Shared Across Equation 9.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rf_q` | A, B | Tissue convective sieving / carry fraction (`0` = sticks to tissue, `1` = rides freely with water) | Higher values strengthen outward pressure-driven drug washout; `0` disables tissue/lymph convection |
| `rf_vasc_q` | B | Capillary-wall convective sieving factor (`1` minus reflection coefficient) | Low for bulky ~150 kDa antibodies (poor convective extravasation); high for small molecules; `0` disables vascular convection |
| `Q_fl_j_to_i` | A | Limited directed Darcy fluid volume flow entering box `i` from neighbor `j` (Step 13) | Higher inflow sweeps neighbor concentration `C_q(t, j)` into box `i`; `0` when fluid does not flow from `j` to `i` |
| `Q_fl_i_to_j` | A | Limited directed Darcy fluid volume flow leaving box `i` toward neighbor `j` (Step 13) | Stronger outward tumor fluid flow flushes local concentration `C_q(t, i)` out of box `i`; `0` when fluid does not flow from `i` to `j` |
| `Q_vasc_in_i` | B | Non-negative capillary filtration fluid inflow into box `i` (Step 13) | Higher inflow pulls blood solute `C_q_blood` into tissue; drops to `0` when `P_fluid_i >= P_cap_eff`, stalling convective delivery |
| `Q_vasc_out_i` | B | Raw non-negative capillary reabsorption fluid outflow from box `i` to blood (Step 13) | Higher outflow pulls local solute `C_q(t, i)` back into blood; `0` when `P_fluid_i <= P_cap_eff` |
| `beta_fl_i` | B | Symmetric fluid outflow limiter factor for box `i` (`[0, 1]`, Step 13) | Throttles capillary reabsorption outflow (`beta_fl_i * Q_vasc_out_i`) to protect `VolFluid_min_i`; `1` when unconstrained |
| `Q_lymph_eff_i` | B | Limited one-way lymphatic fluid drainage rate (Step 13) | Higher drainage in healthy margin clears leaked drug/byproducts faster; `0` in tumor core traps fluid/solutes |
| `C_q_blood` | B | Driving plasma concentration (`C_q(t, c)` for Cat. 1–2; `C_homeo_q` for Cat. 3) | Sets the concentration entering with capillary filtration `Q_vasc_in_i` |

---

#### Equation 9.3: Category 1 Local Box and Peripheral Body Transport ODEs

**Master equations:**

```text
1) Non-tumor peripheral body (a = p_body):
dAmt_q(t, p_body) / dt =
  - k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  - ( k_decay_q + k_bind_q(p_body) ) * Amt_q(t, p_body)

2) Any local-ODE tumor or margin box: a in (Set_Np U Set_loc_q)
dAmt_q(t, a) / dt =
    R_q_inj(t, a)
  + Sum over j in Nbr_a(t) of [ k_diff_q(j, a) * Amt_q(t, j) - k_diff_q(a, j) * Amt_q(t, a) ]
  - k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) )
  - ( k_decay_q + k_bind_q(a) ) * Amt_q(t, a)
  + Conv_nbr_q(t, a)
  + Conv_vl_q(t, a)
```

**High-level structure:** The peripheral body `p_body` acts as a whole-body storage reservoir buffering blood drug levels (Part A), while each local-ODE tumor/margin box `a` evolves as `dAmt_q(t, a) / dt = (Part B: Needle injection + net neighbor diffusion) - (Part C: Net capillary washout to blood) + (Part D: Fluid drag minus decay and cellular binding)`.

##### Part A - Non-Tumor Peripheral Body Reservoir (`dAmt_q(t, p_body) / dt`)

```text
dAmt_q(t, p_body) / dt =
  - k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  - ( k_decay_q + k_bind_q(p_body) ) * Amt_q(t, p_body)
```

- **Why this term exists:** Real drugs do not sit only in blood and the tumor - they soak into muscle, fat, and slow organs (`p_body`) right after an IV dose, and slowly bleed back out into blood later (producing the classic two-phase PK decay curve and driving slow peripheral nerve toxicity in Step 15b).
- **Why this math form:** Writing exchange as `-k_diff_q(p_body, c) * (Amt_q(p_body) - C_q(t, c) * AV_q(p_body))` embeds detailed balance directly: flow automatically reverses sign when `C_q(p_body)` crosses `C_q(t, c)` and stops identically when `C_q(p_body) = C_q(t, c)`.
- **Edge case:** When blood clears fast after an infusion (`C_q(t, c) < C_q(t, p_body)`), the bracket turns positive and `p_body` slowly releases stored drug back into `c`, prolonging low-level exposure.

##### Part B - Local Injection and Shared-Face Neighbor Diffusion

```text
R_q_inj(t, a) + Sum over j in Nbr_a(t) of [ k_diff_q(j, a) * Amt_q(t, j) - k_diff_q(a, j) * Amt_q(t, a) ]
```

- **Why this term exists:** Unifies poorly perfused boxes (`Set_Np`) and intratumoral needle-depot boxes (`Set_loc_q`, Step 10) inside one exact local ODE.
- **Why this math form:** `R_q_inj(t, a)` injects mass locally (`0` outside `Set_loc_q`). The neighbor sum adds inflow from every face neighbor `j` and subtracts outflow to `j`. If a neighbor `j` happens to be well-perfused (`j in Set_Nc \ Set_loc_q`), substituting `Amt_q(t, j) = C_q(t, c) * AV_q(j)` seamlessly supplies drug from the well-perfused rim into the poorly perfused interior.
- **Edge case:** When `a` sits deep in a hypoxic core surrounded by other `Set_Np` boxes, drug must cascade box-by-box from the outer `Set_Nc` rim, naturally creating spatial penetration lag and sanctuary pockets.

##### Part C - Direct Capillary Blood Equilibration (`k_vasc_q`)

```text
- k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) )
```

- **Why this term exists:** Even poorly perfused boxes (`Set_Np`) can retain tiny residual capillaries, and well-perfused needle-depot boxes (`Set_loc_q intersect Set_Nc`) experience strong capillary washout back into the bloodstream.
- **Why this math form:** Factoring out `AV_q(a)` shows this equals `-k_vasc_q(a) * AV_q(a) * (C_q(t, a) - C_q(t, c))`. When blood concentration is higher than local tissue (`C_q(t, c) > C_q(t, a)`), the sign flips positive and capillaries *deliver* drug; after intratumoral injection (`C_q(t, a) >> C_q(t, c)`), the term is negative and capillaries *wash* drug out into `c`.
- **Edge case:** For a completely avascular necrotic core (`k_vasc_q(a) = 0`), capillary exchange shuts off completely.

##### Part D - Spontaneous Decay, Cellular Binding/Consumption, and Fluid Drag

```text
- ( k_decay_q + k_bind_q(a) ) * Amt_q(t, a) + Conv_nbr_q(t, a) + Conv_vl_q(t, a)
```

- **Why this term exists:** Drugs can spontaneously degrade (`k_decay_q`) or get irreversibly bound/metabolized by tumor cells (`k_bind_q(a)` - the "binding-site barrier" that traps drugs in outer cell layers before they reach deep cells), while fluid flow (`Conv_nbr_q + Conv_vl_q`) pushes or flushes dissolved solute.
- **Why this math form:** Multiplying by `Amt_q(t, a)` keeps the ODE strictly linear and guarantees `Amt_q` can never drop below `0` (as `Amt_q -> 0`, loss slows to `0`). Holding `k_bind_q(a)` quasi-static over `[t, t + dt]` (updated each step as a linear function of local cell counts) bridges discrete stochastic cell counts with smooth continuous PK ODEs.
- **Edge case:** When local concentration is much higher than receptor/enzyme saturation `Km_bind_q` (such as receptor-saturating antibodies under TMDD), linear `-k_bind_q * Amt_q` overestimates uptake and can be swapped for saturable Michaelis-Menten uptake `-Vmax_bind_q * C_q / (Km_bind_q + C_q)`.

**How the parts interact:** Penetration into a poorly perfused tumor core is a direct tug-of-war between inward supply (face diffusion from `Set_Nc` + residual `k_vasc_q` + `Conv_vl_q` inflow) and local sinks/barriers (cellular binding `k_bind_q` + decay `k_decay_q` + outward interstitial fluid drag `Conv_nbr_q`).

**Symbol Intuition Table (Shared Across Equation 9.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_q_inj(t, a)` | B | Direct local intratumoral injection rate into box `a` (Step 10) | Builds a high local drug peak inside `Set_loc_q`; `0` for IV-only dosing or outside depot |
| `k_diff_q(p_body, c)` | A | Equilibration speed between non-tumor body tissues and blood | Higher values speed up distribution phase; `0` decouples peripheral body storage |
| `k_vasc_q(a)` | C | Direct capillary exchange rate in box `a` | Higher values speed up both arterial supply (IV) and blood washout (intratumoral depot) |
| `k_decay_q` | D | Spontaneous chemical breakdown / enzymatic inactivation rate | Shortens drug half-life locally in tissue; `0` for chemically stable drugs |
| `k_bind_q(a)` | D | Local cellular uptake / binding sink rate (scales with cell counts) | Higher values steepen drug drop-off into the core (binding-site barrier); `0` if cells do not consume `q` |
| `Conv_nbr_q` | D | Upwind neighbor-to-neighbor convective solute flux from Step 13 Darcy fluid flow (Eq. 9.2) | Outward tumor fluid pressure pushes drugs back across faces against inward diffusion, especially for bulky antibodies |
| `Conv_vl_q` | D | Upwind transvascular and lymphatic convective solute flux from Step 13 (Eq. 9.2) | Capillary filtration pulls blood drug in while lymphatic drainage flushes solute out; stalls when `P_fluid` nears `P_cap_eff` |

---

#### Equation 9.4: Category 1 Central Pool Mass-Conserving ODE (`dAmt_q(t, c) / dt`)

**Master equation:**

```text
dAmt_q(t, c) / dt =
    R_q_sys(t) + MetabIn_q(t) - k_elim_q(t) * Amt_q(t, c)
  + k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
  + Sum over a in (Set_Np U Set_loc_q) of [ k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) ) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
        [ k_diff_q(a, j) * Amt_q(t, a) - k_diff_q(j, a) * C_q(t, c) * AV_q(j) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      [ rf_q * Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
          ( Q_fl_a_to_j * C_q(t, a) - Q_fl_j_to_a * C_q(t, c) ) ]
  + Sum over a in (Set_Np U Set_loc_q) of
      [ rf_vasc_q * ( beta_fl_a * Q_vasc_out_a * C_q(t, a) - Q_vasc_in_a * C_q(t, c) )
        + rf_q * Q_lymph_eff_a * C_q(t, a) ]
```

**High-level structure:** `Rate of change of central blood+Set_Nc mass = (Part A: Systemic sources & organ clearance) + (Part B: Equal-and-opposite return from p_body and capillaries) + (Part C: Equal-and-opposite face diffusion across the Set_Nc boundary) + (Part D: Equal-and-opposite convective return across faces, vessels, and lymphatics)`.

##### Part A - Systemic Dosing, Metabolic Inflow, and Organ Elimination

```text
R_q_sys(t) + MetabIn_q(t) - k_elim_q(t) * Amt_q(t, c)
```

- **Why this term exists:** This is the core systemic PK engine: drugs enter blood via IV infusion (`R_q_sys`) or liver conversion from a parent prodrug (`MetabIn_q`, Step 17), and leave the body through hepatic/renal elimination (`k_elim_q(t)`, Step 15).
- **Why this math form:** Using time-dependent `k_elim_q(t)` (held quasi-static over each step) links liver and kidney damage directly back into blood drug clearance while keeping the ODE strictly linear during `[t, t + dt]`.
- **Edge case:** If liver or kidney damage lowers `k_elim_q(t)`, blood concentration `C_q(t, c)` stays elevated longer - naturally creating a clinical overdose/toxicity spiral.

##### Part B - Equal-and-Opposite Peripheral Body and Capillary Return

```text
+ k_diff_q(p_body, c) * ( Amt_q(t, p_body) - C_q(t, c) * AV_q(p_body) )
+ Sum over a in (Set_Np U Set_loc_q) of [ k_vasc_q(a) * ( Amt_q(t, a) - C_q(t, c) * AV_q(a) ) ]
```

- **Why this term exists:** Every molecule that leaves `c` into `p_body` or crosses capillary walls into a local-ODE box `a` must be deducted from `c`, and every molecule washing back out of `a` (for example, from an intratumoral injection) must be added to `c`.
- **Why this math form:** These two terms are the **exact sign-reversed twins** of the capillary and peripheral-exchange terms in Equation 9.3, summed over the union `Set_Np U Set_loc_q` so boxes belonging to both `Set_Np` and `Set_loc_q` are counted strictly once.
- **Edge case:** After a local intratumoral injection (`Amt_q(t, a) >> C_q(t, c) * AV_q(a)`), this term becomes positive and captures exact systemic spillover into the bloodstream (which then drives any mild systemic organ toxicity in Step 15).

##### Part C - Equal-and-Opposite Diffusive Boundary Return

```text
+ Sum over a in (Set_Np U Set_loc_q) of
    Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
      [ k_diff_q(a, j) * Amt_q(t, a) - k_diff_q(j, a) * C_q(t, c) * AV_q(j) ]
```

- **Why this term exists:** Because well-perfused boxes `j in Set_Nc \ Set_loc_q` are lumped inside the central pool `c` (and do not run their own ODE), any drug diffusing across a shared face between a local-ODE box `a` and a well-perfused neighbor `j` enters or leaves `Amt_q(t, c)`.
- **Why this math form:** Summing over every interface pair `(a, j)` where `a in (Set_Np U Set_loc_q)` and `j in (Set_Nc \ Set_loc_q)` creates the exact negative mirror of the `(j, a)` face-diffusion terms in Equation 9.3(2).
- **Edge case:** If all tumor boxes are poorly perfused (`Set_Nc` empty), this double sum vanishes cleanly.

##### Part D - Equal-and-Opposite Convective Return (Faces, Capillaries, and Lymphatics)

```text
+ Sum over a in (Set_Np U Set_loc_q) of
    [ rf_q * Sum over j in (Nbr_a(t) intersect (Set_Nc \ Set_loc_q)) of
        ( Q_fl_a_to_j * C_q(t, a) - Q_fl_j_to_a * C_q(t, c) ) ]
+ Sum over a in (Set_Np U Set_loc_q) of
    [ rf_vasc_q * ( beta_fl_a * Q_vasc_out_a * C_q(t, a) - Q_vasc_in_a * C_q(t, c) )
      + rf_q * Q_lymph_eff_a * C_q(t, a) ]
```

- **Why this term exists:** Just like diffusion, convective fluid drag across the `(Set_Np U Set_loc_q) <-> (Set_Nc \ Set_loc_q)` boundary and across capillary/lymphatic walls must conserve total drug mass in the body.
- **Why this math form:** Every convective term is the exact opposite of Equation 9.2 applied to `a in (Set_Np U Set_loc_q)`. Note that lymphatic drainage `+ rf_q * Q_lymph_eff_a * C_q(t, a)` returns solute to central blood `c` because lymphatic vessels physically empty back into the central venous bloodstream (the thoracic duct).
- **Edge case:** Summing `dAmt_q/dt` across `c`, `p_body`, and every `a in (Set_Np U Set_loc_q)` cancels Parts B, C, and D identically to `0`, leaving exact global mass balance: `d(Total Body Mass)/dt = Total Dosing + Metabolic Production - Central Elimination - Local Decay & Binding`.

**How the parts interact:** Parts B, C, and D guarantee airtight bookkeeping across the hybrid boundary separating well-perfused lumped boxes (`Set_Nc \ Set_loc_q`) from individually solved spatial boxes (`Set_Np U Set_loc_q`), whether a drug is infused IV into `c` or injected directly into a tumor depot.

**Symbol Intuition Table (Shared Across Equation 9.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_q_sys(t)` | A | Systemic IV administration rate into blood `c` | Directly drives blood peak `C_q(t, c)`; `0` between infusions or for pure intratumoral therapy |
| `MetabIn_q(t)` | A | Hepatic/systemic production of active metabolite `q` from parent drugs (Step 17) | Acts as a delayed internal source for prodrug metabolites; `0` for parent drugs |
| `k_elim_q(t)` | A | Organ-dependent systemic clearance rate from blood (Step 15) | Higher values shorten systemic half-life; drops when `Dmg_liver` or `Dmg_kidney` rises |
| `Set_Np U Set_loc_q` | B, C, D | Exact set of boxes running individual local ODEs for substance `q` | Prevents double-counting boxes that are both poorly perfused and inside a needle depot |
| `Nbr_a intersect (Set_Nc \ Set_loc_q)` | C, D | Well-perfused neighbors of `a` whose mass lives inside central pool `c` | Defines the exact spatial boundary where local box fluxes must return to `dAmt_q(t, c) / dt` |

---

#### Equation 9.5: Category 2 Homeostatic Clamp vs. Category 3 Endogenous Transport ODE

**Master equations:**

```text
Category 2 (Homeostatic solutes, q in Set_sub_homeo, e.g., O2, glucose):
  C_q(t, comp)   = C_homeo_q                  for all comp in Set_Sc
  Amt_q(t, comp) = C_homeo_q * AV_q(comp)     for all comp in Set_Sc
  (For a in Set_Np: solve Eq. 9.3(2) with R_q_inj = 0, k_decay_q = 0, and C_q(t, c) = C_homeo_q.)

Category 3 (Endogenous / tumor-produced substances, q in Set_sub_endo, e.g., MMP, acid, lysis):
  Solved across ALL active boxes i in Set_grid_active(t) (both Set_Nc and Set_Np):
  dAmt_q(t, i) / dt =
      Prod_q(t, i)
    + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
    - k_vasc_q(i) * ( Amt_q(t, i) - C_homeo_q * AV_q(i) )
    - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
    + Conv_nbr_q(t, i)
    + Conv_vl_q(t, i)
```

**High-level structure:** Both Category 2 and Category 3 fix systemic arterial blood at a steady physiological baseline `C_homeo_q`, but they treat well-perfused tumor boxes (`Set_Nc`) in opposite ways because blood-supplied nutrients enter *from* blood whereas tumor-secreted molecules originate *inside* tissue.

##### Part A - Category 2 Homeostatic Clamping (`O2`, Glucose, Nutrients)

```text
C_q(t, comp)   = C_homeo_q                  for all comp in Set_Sc
Amt_q(t, comp) = C_homeo_q * AV_q(comp)     for all comp in Set_Sc
```

- **Why this term exists:** If you ran a Category 1 central ODE for oxygen with `k_elim_O2 = 0`, peripheral and tumor cell consumption (`k_bind_O2 > 0` in `Set_Np`) would continuously drain oxygen out of blood `c` until the simulated patient suffocated. In reality, lungs and liver automatically replenish arterial blood oxygen and glucose.
- **Why this math form:** Replacing the central ODE with a fixed Dirichlet boundary condition `C_q = C_homeo_q` across `Set_Sc` supplies steady arterial oxygen/nutrients at the well-perfused rim, while solving Equation 9.3(2) on `Set_Np` still allows oxygen and glucose to drop steeply inside poorly perfused cores as cells consume them (`-k_bind_q * Amt_q`).
- **Edge case:** When outer tumor cells die (e.g., after early radiation fractions in Step 20c), their `k_bind_O2` drops, allowing oxygen from clamped `Set_Nc` to diffuse deeper into `Set_Np` (reoxygenation).

##### Part B - Category 3 All-Box Local Transport ODE (`MMP`, `acid`, `lysis`, Local Prodrugs)

```text
dAmt_q(t, i) / dt =
    Prod_q(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_homeo_q * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

- **Why this term exists:** Tumor-secreted molecules (`MMP` chewing collagen at the invasive rim, `acid` secreted by glycolytic cells, `lysis` alarms spilled by dying cells) are produced *locally* inside both well-perfused and poorly perfused boxes. If we applied the `Set_Nc` shortcut (`C_q(t, i) = C_q(t, c)`) here, all `MMP` or `lysis` secreted at the well-perfused tumor rim would instantly vanish into the entire body's blood volume.
- **Why this math form:** Solving the local ODE on **every** active box `i` lets `Prod_q(t, i)` build realistic local concentrations even in `Set_Nc`, while the capillary term `-k_vasc_q(i) * (Amt_q(t, i) - C_homeo_q * AV_q(i))` acts as finite-rate blood washout/buffering:
  - *When `C_homeo_q = 0` (`MMP`, `lysis`, local prodrugs):* simplifies to pure washout `-k_vasc_q(i) * Amt_q(t, i)`.
  - *When `C_homeo_q > 0` (`acid`):* arterial blood buffers pH back toward normal physiological baseline `C_homeo_acid` (strongly in well-perfused `Set_Nc`, weakly in hypoxic `Set_Np`).
- **Edge case:** In a well-perfused healthy margin box (`Prod_q = 0`, high `k_vasc_q`), `C_q(t, i)` relaxes smoothly to `C_homeo_q`; in a poorly perfused core (`k_vasc_q ~ 0`, `Prod_q > 0`), `acid` and `lysis` accumulate sharply and diffuse outward across faces into neighboring boxes.

**How the parts interact:** Partitioning `Set_sub` into Categories 1, 2, and 3 lets one unified finite-volume transport engine simultaneously model systemic drugs (Category 1), arterial-clamped hypoxia/starvation gradients (Category 2), and local microenvironmental secretions buffered by blood flow (Category 3) without duplicating transport physics or breaking conservation.

**Symbol Intuition Table (Shared Across Equation 9.5)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `C_homeo_q` | A, B | Fixed physiological arterial blood concentration | Sets arterial supply for Cat. 2 (`O2`/glucose) and blood buffering target for Cat. 3 (`0` for `MMP`/`lysis`, `> 0` for `acid`) |
| `Prod_q(t, i)` | B | Local tissue secretion or death-release source rate (Steps 11, 17) | Directly raises local `C_q(t, i)` above blood baseline; if `0`, box relaxes toward `C_homeo_q` |
| `k_vasc_q(i)` | B | Local capillary washout / buffering speed in box `i` | High in `Set_Nc` (fast washout/pH buffering), low in `Set_Np` (traps acid, MMP, and lysis in core) |
| `k_decay_q` | B | Natural enzymatic breakdown (e.g., TIMP inactivation of MMP, cytokine decay) | Limits how far locally produced signals travel before disappearing; `0` for conserved protons (`acid`) |
| `k_bind_q(i)` | A, B | Local cellular consumption/binding rate | Drives hypoxia/starvation drop-off in `Set_Np` for Cat. 2; optional local uptake sink for Cat. 3 |

---

### Intuition for Step 10: Direct Intratumoral Injection

*[<- Back to Step 10 Equations](#step-10-direct-intratumoral-injection)*

---

#### Equation 10.1: Split Administration, Spatial Depot Weights, Bolus Injection, and Carrier Fluid

**Master equations:**

```text
R_q(t)        = R_q_sys(t) + Sum over i in Set_grid_active(t) of R_q_inj(t, i)
R_q_inj(t, i) = w_inj_q,i * R_q_loc(t)       (with w_inj_q,i >= 0, Sum over i of w_inj_q,i = 1)

Instantaneous bolus at time t0:
Amt_q(t0+, i) = Amt_q(t0-, i) + w_inj_q,i * Dose_q

Carrier liquid inflow into Step 13 fluid balance:
Q_inj_i(t)    = w_inj_q,i * R_vol_inj(t)
```

**High-level structure:** Treat a needle injection as a **finite mass source** (plus its physical carrier liquid) spread across the needle-track boxes, rather than clamping concentration at a fixed value.

##### Part A - Continuous Administration Split & Depot Weights (`R_q_inj` and `w_inj_q,i`)

```text
R_q(t)        = R_q_sys(t) + Sum over i in Set_grid_active(t) of R_q_inj(t, i)
R_q_inj(t, i) = w_inj_q,i * R_q_loc(t)       (w_inj_q,i >= 0, Sum over i of w_inj_q,i = 1)
```

- **Why this term exists:** A patient may receive the same drug intravenously (systemic `R_q_sys`), via slow intratumoral infusion (`R_q_loc`), or both. In real tissue, injected fluid does not stay inside an infinitely thin point; it spreads across a small needle track or depot.
- **Why this math form:**
  - *Source term instead of a fixed concentration clamp:* Clamping `C_q(t, i)` (like Category 2 oxygen in Step 9) would supply infinite drug mass forever. Adding `R_q_inj(t, i)` directly into `dAmt_q / dt` injects an exact, finite mass per unit time.
  - *Normalized weights `Sum w_inj_q,i = 1`:* Guarantees that summing `R_q_inj(t, i)` across all boxes recovers `R_q_loc(t)` identically (zero mass lost or duplicated), while letting a single-box injection (`w_inj_q,i = 1` on one box, `0` elsewhere) and a multi-box needle track share the exact same equation.
- **Edge case:** Setting `R_q_loc(t) = 0` (or `Dose_q = 0`) cleanly reduces Step 10 to standard IV-only therapy (`R_q(t) = R_q_sys(t)`).

##### Part B - Instantaneous Bolus Jump & Physical Carrier Fluid (`Dose_q` and `Q_inj_i`)

```text
Amt_q(t0+, i) = Amt_q(t0-, i) + w_inj_q,i * Dose_q
Q_inj_i(t)    = w_inj_q,i * R_vol_inj(t)
```

- **Why this term exists:** Clinical needle injections often happen over seconds to minutes (a bolus, much faster than a simulation step), and the drug is dissolved in physical liquid (saline/buffer) that transiently raises local tissue fluid pressure.
- **Why this math form:** Adding `w_inj_q,i * Dose_q` directly to `Amt_q` (not `C_q`) ensures the injected drug mass is conserved regardless of box size `V_geom_i` or partition coefficient `K_part_q(i)`. Routing the carrier liquid `Q_inj_i(t) >= 0` into Step 13 *after* the outflow limiter `beta_fl_i` means injecting liquid can never violate the `VolFluid_min_i` floor; instead, it briefly boosts `P_fluid_i`, which then pushes fluid and dissolved drug outward into surrounding tumor boxes via Step 9's convective drag (`Conv_nbr_q`).
- **Edge case:** If a highly concentrated micro-injection has negligible physical liquid volume (`R_vol_inj = 0`), `Q_inj_i = 0` and the drug spreads purely by diffusion and existing interstitial flows.

**How the parts interact:** Because `w_inj_q,i` distributes both the drug mass and its carrier fluid over the exact same depot boxes, the injection volume physically helps drive convection-enhanced spread away from the needle tip while `Sum w_inj_q,i = 1` keeps both drug mass and injected water strictly conserved.

**Symbol Intuition Table (Shared Across Equation 10.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_q_sys(t)` | A | Systemic IV administration rate of substance `q` into central blood `c` | Directly increases whole-body blood exposure `C_q(t, c)`; `0` for pure intratumoral therapy or between IV infusions |
| `R_q_loc(t)` | A | Total local intratumoral needle infusion rate of substance `q` across the depot | Drives higher local tumor concentration with lower systemic spillover; `0` for IV-only therapy |
| `w_inj_q,i` | A, B | Fraction of needle dose and carrier liquid deposited into box `i` | Concentrating `w_inj_q,i` on fewer boxes creates a sharper local peak; `0` means box `i` is outside the needle track |
| `Dose_q` | B | Total drug amount delivered in an instantaneous needle bolus at `t0` | Immediately raises `Amt_q(t0+, i)` and `C_q(t0+, i) = Amt_q / AV_q(i)` inside depot boxes |
| `R_vol_inj(t)` | B | Total physical liquid volume injection rate of the needle carrier medium | Higher total fluid rate strengthens local pressure build-up across the depot; `0` disables carrier-volume pressure |
| `Q_inj_i(t)` | B | Per-box physical liquid carrier inflow rate entering box `i` (`w_inj_q,i * R_vol_inj`) | Transiently spikes `P_fluid_i` (Step 13), pushing drug outward by convection; `0` outside the needle depot or when `R_vol_inj = 0` |

---

#### Equation 10.2: Local-ODE Depot Set (`Set_loc_q`), Depot Transport, and Central Pool Handoff

**Master equations:**

```text
Active local-ODE set criterion (for depot and affected neighbors):
  i in Set_loc_q   while   | C_q(t, i) - C_q(t, c) | > tol_loc_q

Local depot transport ODE for every i in Set_loc_q:
dAmt_q(t, i) / dt =
    R_q_inj(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_q(t, c) * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)

Central pool handoff for any well-perfused box i in (Set_loc_q intersect Set_Nc):
  On entering Set_loc_q:  AV_q(c) <- AV_q(c) - AV_q(i),   Amt_q(c) <- Amt_q(c) - Amt_q(i)
  On leaving Set_loc_q:   AV_q(c) <- AV_q(c) + AV_q(i),   Amt_q(c) <- Amt_q(c) + Amt_q(i)
```

**High-level structure:** Temporarily suspend the well-perfused uniform-blood shortcut (`C_q(t, i) = C_q(t, c)`) on the needle depot and its immediate halo (`Set_loc_q`), evolve those boxes with full local transport coupled to dynamic blood `C_q(t, c)`, and return them cleanly to the central pool once the local spike washes out.

##### Part A - Dynamic Local-ODE Set (`Set_loc_q` and `tol_loc_q`)

```text
i in Set_loc_q   while   | C_q(t, i) - C_q(t, c) | > tol_loc_q
```

- **Why this term exists:** In Step 9, well-perfused boxes (`Set_Nc`) skip their own ODE by assuming `C_q(t, i) = C_q(t, c)`. If you inject a needle directly into a well-perfused tumor rim box, that shortcut fails completely - it would instantly dilute the needle dose across the entire body's blood volume (`AV_q(c)`), erasing the local concentration peak.
- **Why this math form:** Pulling the depot boxes (and neighbors whose concentrations diverge from blood by more than `tol_loc_q`) into `Set_loc_q` overrides the shortcut *only where and when needed*, keeping the rest of `Set_Nc` fast and cheap to compute. Once washout brings `|C_q(t, i) - C_q(t, c)| <= tol_loc_q`, well-perfused boxes seamlessly revert to the uniform central pool.
- **Edge case:** Smaller `tol_loc_q` tracks the fading tail of the local depot longer at slightly higher ODE cost; poorly perfused boxes (`Set_Np`) already run their own local ODE anyway, so `Set_loc_q` only changes ODE count on `Set_Nc` boxes.

##### Part B - Local Depot ODE Coupled to Dynamic Blood (`C_q(t, c)`)

```text
dAmt_q(t, i) / dt =
    R_q_inj(t, i)
  + Sum over j in Nbr_i(t) of [ k_diff_q(j, i) * Amt_q(t, j) - k_diff_q(i, j) * Amt_q(t, i) ]
  - k_vasc_q(i) * ( Amt_q(t, i) - C_q(t, c) * AV_q(i) )
  - ( k_decay_q + k_bind_q(i) ) * Amt_q(t, i)
  + Conv_nbr_q(t, i)
  + Conv_vl_q(t, i)
```

- **Why this term exists:** Even though this ODE looks nearly identical to Step 9's Category 3 endogenous ODE, an injected Category 1 drug washes into the **real dynamic bloodstream** and circulates to the rest of the body rather than vanishing into a fixed zero baseline.
- **Why this math form:** Notice the crucial difference inside the capillary term: it uses `-k_vasc_q(i) * (Amt_q(t, i) - C_q(t, c) * AV_q(i))` with **dynamic** `C_q(t, c)` instead of a clamped `C_homeo_q`. Immediately after injection, `C_q(t, i) >> C_q(t, c)`, so the drug acts strongly in the depot while gradually washing into blood `c` at rate `k_vasc_q(i)` (faster in well-perfused rim depots, slower in poorly perfused cores) and spreading across neighbor faces by diffusion (`k_diff_q`) and fluid drag (`Conv_nbr_q`).
- **Edge case:** For bulky antibodies (`anti_PD1`, `anti_CTLA4`) injected intratumorally, low `k_vasc_q` and `D_eff_q` keep concentration high inside the tumor while systemic blood `C_q(t, c)` stays low - directly explaining why intratumoral immunotherapy triggers far less autoimmune organ damage (`DmgRate_irAE_org` in Step 15b) than IV dosing.

##### Part C - Exact Volume & Mass Conservation Handoff with Central Pool `c`

```text
On entering Set_loc_q (for i in Set_Nc):  AV_q(c) <- AV_q(c) - AV_q(i),   Amt_q(c) <- Amt_q(c) - Amt_q(i)
On leaving  Set_loc_q (for i in Set_Nc):  AV_q(c) <- AV_q(c) + AV_q(i),   Amt_q(c) <- Amt_q(c) + Amt_q(i)
```

- **Why this term exists:** Because central pool `c` equals `c_non U (Set_Nc \ Set_loc_q)`, leaving a depot box's volume and mass inside `AV_q(c)` and `Amt_q(t, c)` while also solving its own ODE in `Set_loc_q` would double-count that box and violate mass conservation.
- **Why this math form:** Subtracting `AV_q(i)` and `Amt_q(t, i)` on entry cleanly separates box `i` from `c` without changing `C_q(t, c)` (since `Amt_q(i) / AV_q(i) = C_q(t, c)` before injection). While `i` stays in `Set_loc_q`, its exact opposite capillary washout, shared-face diffusion, and convective fluxes enter `dAmt_q(t, c) / dt` in Step 9 (Equation 9.4). Adding `AV_q(i)` and `Amt_q(t, i)` back on exit preserves total body mass identically.
- **Edge case:** Total injected drug always satisfies exact global accounting: `Sum of injected dose = drug in tumor boxes + drug in (c, p_body) + eliminated + decayed/bound`.

**How the parts interact:** Parts A, B, and C turn direct intratumoral injection into a seamless local zoom lens on top of Step 9's PK engine: the moment a needle hits the tumor, `Set_loc_q` peels only the affected boxes off the central shortcut (and triggers Step 14 octree splitting if those boxes are coarse), tracks the sharp depot peak and slow systemic spillover with zero mass leak, and folds the boxes back into `c` once equilibrium returns.

**Symbol Intuition Table (Shared Across Equation 10.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Set_loc_q` | A, B, C | Active set of depot and halo boxes running individual local ODEs for `q` | Larger `Set_loc_q` captures a wider local concentration halo around the needle; empty when no local peak remains |
| `tol_loc_q` | A | Concentration gap threshold for a well-perfused box to exit `Set_loc_q` | Smaller `tol_loc_q` gives tighter accuracy before rejoining `c`; larger values fold boxes back into `c` sooner |
| `k_vasc_q(i)` | B | Local capillary washout speed draining the needle depot into blood `c` | Higher values flush injected drug out of the tumor into blood faster (higher systemic spillover, shorter local peak) |
| `C_q(t, c)` | A, B | Dynamic systemic blood concentration (not clamped to `C_homeo_q`) | Rises as depot washes out; governs systemic side effects (Step 15) and sets equilibrium floor for depot washout |
| `AV_q(i)` | C | Apparent distribution volume of depot box `i` | Temporarily subtracted from `AV_q(c)` when a well-perfused box enters `Set_loc_q`, and restored on exit to avoid double-counting |
| `AV_q(c)` | C | Apparent distribution volume of the central pool (`c_non U (Set_Nc \ Set_loc_q)`) | Decreases by `AV_q(i)` on depot entry and increases back on exit so `C_q(t, c)` and total drug mass stay exact |

---

### Intuition for Step 11: Tissue Volume Bookkeeping, Cell Swelling, and Debris Clearance

*[<- Back to Step 11 Equations](#step-11-tissue-volume-bookkeeping-cell-swelling-and-debris-clearance)*

---

#### Equation 11.1: Mutually Exclusive Physical Volume Budget and Cellular Volume (`V_phys_i`, `VolCell_i`)

```text
V_phys_i(t)  = VolCell_i(t) + VolECM_i(t) + VolFluid_i(t) + VolDead_i(t) + VolOther_i(t)

VolCell_i(t) = ( Sum over s in Set_live of [ N_i,s(t) * cellSize_i,s(t) ] )
             + Mac_i(t) * cellSize_Mac
             + ( E_iA(t) + E_iX(t) ) * cellSize_T
             + ( E_CAR_iA(t) + E_CAR_iX(t) ) * cellSize_CAR
```

**Core idea:** A fixed 3D box's physical tissue volume is the sum of five strictly non-overlapping physical compartments, so water, cells, matrix, and debris are never double-counted and MRI-visible tumor volume reflects more than just cancer cell counts.

**Why it is shaped this way:**
- **Five mutually exclusive buckets in `V_phys_i`:** Water bound inside collagen belongs strictly to `VolECM_i`, free interstitial water belongs strictly to `VolFluid_i`, living vessel-wall endothelial cells belong to `VolCell_i` while the hollow blood-vessel interior (lumen) belongs to `VolOther_i`, and dead uncleared carcasses sit in `VolDead_i` until cleared. Keeping the buckets disjoint makes physical pressure (`V_phys_i / V_geom_i` in Step 13) and solid packing (Step 12) exact.
- **Including continuous immune pools in `VolCell_i`:** Adding `Mac_i`, `E_iA + E_iX`, and `E_CAR_iA + E_CAR_iX` directly into `VolCell_i` (while keeping them excluded from integer `Set_live`) ensures that heavy T-cell, macrophage, or CAR-T infiltration physically takes up space and raises pressure - naturally reproducing clinical **pseudoprogression** (a tumor temporarily swelling on MRI because immune cells flooded in, even as cancer cells are dying).
- **State-specific `cellSize_i,s(t)`:** Multiplying each live state `s` by its own local size lets swollen high-damage cells, large senescent cells, and compact immune cells occupy different amounts of space inside the same box.

**Extreme-case checks:**
- *When treatment kills cancer cells rapidly while immune cells rush in:* `N_i,s * cellSize_i,s` drops, but `VolDead_i` and immune volume jump, so `V_phys_i` shrinks much more slowly than live cancer cell count.
- *When no extra acellular structures are tracked:* Setting `VolOther_i(t) = 0` leaves the four core tissue phases intact.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `V_phys_i(t)` | Total physical volume of all tissue material currently inside box `i` | Exceeding `V_geom_i` raises `P_fluid_i` (Step 13) and drives fluid/cells outward; dropping below draws tissue/fluid inward |
| `VolCell_i(t)` | Physical volume of all live integer cells and continuous immune pools in box `i` | Raises `phi_solid_i` and `P_solid_i` (Step 12); immune influx can swell `VolCell_i` (pseudoprogression) even as cancer cells die |
| `VolECM_i(t)` | Hydrated physical volume of the extracellular matrix scaffold in box `i` | Raises `phi_solid_i` and `P_solid_i` (Step 12), and physically slows cell crawling and immune entry |
| `VolDead_i(t)` | Physical volume of uncleared dead cell debris in box `i` | Raises `phi_solid_i` and `P_solid_i` (Step 12), keeping MRI-visible mass elevated until macrophages or autolysis clear it |
| `VolOther_i(t)` | Physical volume of other explicitly modeled acellular space (e.g., vessel lumens) in box `i` | Occupies solid packing fraction `phi_solid_i`; equals `0` if no extra acellular components are modeled |
| `VolFluid_i(t)` | Free interstitial water volume (excluding ECM-bound water) | Acts as the water reservoir for cell swelling and mitosis, and carries convective drug flow |
| `cellSize_i,s(t)` | Current average individual volume of integer state `s` in box `i` | Dynamic per box and state so drug-induced swelling or osmotic shrinkage directly changes `VolCell_i` |
| `cellSize_Mac` | Average individual physical volume of a macrophage | Larger values mean macrophage recruitment adds more physical volume to `VolCell_i` |
| `cellSize_T` | Average individual physical volume of an endogenous T cell | Larger values mean T-cell infiltration (`E_iA + E_iX`) creates more physical swelling (pseudoprogression) |
| `cellSize_CAR` | Average individual physical volume of a CAR-T cell | Larger values mean CAR-T infiltration and local expansion (`E_CAR_iA + E_CAR_iX`) add more volume to `VolCell_i` |

---

#### Equation 11.2: Dynamic Cell Swelling and Shrinkage (`targetCellSize_i,s`, `cellSize_i,s_raw`)

**Master equations:**

```text
cellEffect_i,s(t)        = Sum over q in Set_sub of
                           [ beta_vol_s,q * ( C_q(t, i) / (K_vol_s,q + C_q(t, i)) - C_ref_q / (K_vol_s,q + C_ref_q) ) ]
targetCellSize_i,s(t)    = baseCellSize_s * exp( cellEffect_i,s(t) )

cellSize_i,s_raw(t + dt) = cellSize_i,s(t)
                         + ( targetCellSize_i,s(t) - cellSize_i,s(t) ) * ( 1 - exp( -dt / tau_vol_s ) )
```

**High-level structure:** First compute the equilibrium cell size `targetCellSize_i,s` dictated by local drug and osmotic concentrations (Part A), then move the cell's current volume smoothly toward that target over step `dt` with a realistic response lag (Part B).

##### Part A - Centered Saturating Effect and Exponential Target Volume

```text
cellEffect_i,s(t)     = Sum over q in Set_sub of
                        [ beta_vol_s,q * ( C_q(t, i) / (K_vol_s,q + C_q(t, i)) - C_ref_q / (K_vol_s,q + C_ref_q) ) ]
targetCellSize_i,s(t) = baseCellSize_s * exp( cellEffect_i,s(t) )
```

- **Why this term exists:** Dying or stressed cells rarely stay fixed in size - membrane-disrupting toxins and hypoxia cause osmotic swelling (oncosis before necrosis), while other drugs or hyperosmotic shifts cause shrinkage.
- **Why this math form:**
  - *Michaelis-Menten saturation `C_q / (K_vol + C_q)`:* Bounds each substance's swelling or shrinking influence so extreme drug concentrations cannot blow up a cell to infinite volume.
  - *Reference centering `- C_ref_q / (K_vol + C_ref_q)`:* Ensures that when all substances sit at their normal reference levels (`C_q = C_ref_q`), `cellEffect_i,s = 0` and `targetCellSize_i,s = baseCellSize_s` identically.
  - *Exponential scaling `baseCellSize_s * exp(...)`:* Guarantees `targetCellSize_i,s > 0` strictly (a cell can never shrink to zero or negative volume even when multiple shrinking agents combine with `beta_vol_s,q < 0`).
- **Edge case:** Setting `beta_vol_s,q = 0` for all `q` turns off dynamic swelling and locks `targetCellSize_i,s = baseCellSize_s`.

##### Part B - Exact Exponential Relaxation Lag (`cellSize_i,s_raw`)

```text
cellSize_i,s_raw(t + dt) = cellSize_i,s(t)
                         + ( targetCellSize_i,s(t) - cellSize_i,s(t) ) * ( 1 - exp( -dt / tau_vol_s ) )
```

- **Why this term exists:** Water takes physical time to cross a cell membrane; cells do not snap instantaneously to a new volume the millisecond a drug bolus arrives.
- **Why this math form:** This is the exact analytical solution to the first-order relaxation ODE `d(cellSize)/dt = (targetCellSize - cellSize) / tau_vol_s` over `[t, t + dt]`. Because `1 - exp(-dt / tau_vol_s)` lies strictly in `(0, 1)`, the updated size is always a convex blend between the old size and the target - it can never overshoot or oscillate, even if `dt` is larger than `tau_vol_s` (unlike naive Euler stepping `dt / tau_vol_s`, which blows up when `dt > tau_vol_s`).
- **Edge case:** When `tau_vol_s << dt` (very fast osmosis), `1 - exp(-dt / tau_vol_s) -> 1` and `cellSize_i,s_raw` reaches `targetCellSize_i,s` within one step; when `tau_vol_s >> dt`, volume drifts slowly over many steps.

**How the parts interact:** Part A sets a strictly positive, bounded biological destination, Part B moves the cell smoothly toward that destination without numerical overshoot, and Equation 11.4 then caps the `_raw` result against available free interstitial water so swelling never creates water out of thin air.

**Symbol Intuition Table (Shared Across Equation 11.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `baseCellSize_s` | A | Reference volume of state `s` under baseline conditions (`C_q = C_ref_q`) | Directly scales equilibrium cell size |
| `beta_vol_s,q` | A | Swelling (`> 0`) or shrinking (`< 0`) strength of substance `q` on state `s` | Larger magnitude drives stronger volume change; `0` means `q` does not change cell size |
| `K_vol_s,q` | A | Half-maximal concentration for substance `q`'s volume effect | Higher `K_vol_s,q` delays swelling/shrinkage until higher concentrations are reached |
| `C_ref_q` | A | Baseline reference concentration of substance `q` | Defines the neutral concentration where `q` contributes `0` to `cellEffect_i,s` |
| `tau_vol_s` | B | Characteristic time constant for osmotic water adjustment | Larger `tau_vol_s` creates a slower, smoother volume lag; near `0` causes near-instant adjustment |

---

#### Equation 11.3: Extracellular Matrix (ECM) Remodeling and MMP Degradation

**Master equations:**

```text
ECMsynth_i(t)    = Sum over s in Set_live of [ ecmProd_s * N_i,s(t) ]
Prod_MMP(t, i)   = ( Sum over s in Set_live of [ p_mmp_s * N_i,s(t) ] ) + p_mmp_Mac * Mac_i(t)

ECMdegCoeff_i(t) = ( k_deg_0 + k_deg_max * h_MMP(t, i) )
                 * exp( Sum over q in Set_sub with q != MMP of [ beta_deg_q * dh_q(t, i) ] )

If ECMdegCoeff_i(t) > 0:
  ECMamt_i(t + dt) = ECMamt_i(t) * exp( -ECMdegCoeff_i(t) * dt )
                   + ( ECMsynth_i(t) / ECMdegCoeff_i(t) ) * ( 1 - exp( -ECMdegCoeff_i(t) * dt ) )
Else:
  ECMamt_i(t + dt) = ECMamt_i(t) + ECMsynth_i(t) * dt

VolECM_i(t + dt) = ECMamt_i(t + dt) * ECMspecVol_i
```

**High-level structure:** Live cells continuously build collagen scaffold (`ECMsynth_i`) while secreting matrix-chewing enzymes (`Prod_MMP`) that accelerate scaffold breakdown (`ECMdegCoeff_i`); an exact exponential update evolves dry scaffold mass without ever going negative, then converts it to hydrated physical volume.

##### Part A - Cellular ECM Synthesis and MMP Enzyme Secretion

```text
ECMsynth_i(t)  = Sum over s in Set_live of [ ecmProd_s * N_i,s(t) ]
Prod_MMP(t, i) = ( Sum over s in Set_live of [ p_mmp_s * N_i,s(t) ] ) + p_mmp_Mac * Mac_i(t)
```

- **Why this term exists:** Fibroblasts and tumor cells actively deposit dense fibrotic stroma (`ecmProd_s`) that traps drugs and immune cells, while invasive tumor clones, stromal cells, and macrophages secrete MMPs (`p_mmp_s`, `p_mmp_Mac`) to chew pathways open for migration and invasion.
- **Why this math form:** Summing per-cell production linearly across local cell counts makes both `ECMsynth_i` and `Prod_MMP` extensive (strictly conserved when boxes split or merge in Step 14). Routing `Prod_MMP` into Step 9's Category 3 PK ODE lets MMP enzymes diffuse slightly into neighboring healthy-margin boxes ahead of the invading tumor front.
- **Edge case:** In an empty necrotic core (`N_i,s = 0`, `Mac_i = 0`), both synthesis and MMP secretion drop to `0`, leaving denatured collagen scaffold sitting in place until enzymes diffuse in or spontaneous turnover clears it.

##### Part B - Effective ECM Degradation Rate (`ECMdegCoeff_i`)

```text
ECMdegCoeff_i(t) = ( k_deg_0 + k_deg_max * h_MMP(t, i) )
                 * exp( Sum over q in Set_sub with q != MMP of [ beta_deg_q * dh_q(t, i) ] )
```

- **Why this term exists:** Collagen breaks down slowly on its own (`k_deg_0`), much faster when MMP enzymes are present (`k_deg_max * h_MMP`), and its breakdown speed is modulated by the surrounding microenvironment (for example, acidic tissue boosts protease activity with `beta_deg_acid > 0`, while an MMP-inhibitor drug suppresses it with `beta_deg_drug < 0`).
- **Why this math form:** Putting `k_deg_max * h_MMP` additively beside `k_deg_0` allows MMP to drive degradation even if spontaneous turnover `k_deg_0 = 0`, while multiplying by `exp(Sum beta_deg_q * dh_q)` keeps `ECMdegCoeff_i >= 0` strictly under strong inhibitors. Using centered `dh_q` (from Step 7a) ensures normal healthy oxygen, glucose, and arterial pH contribute `0` inside the exponent so `k_deg_0` stays unshifted at healthy baseline.
- **Edge case:** With no MMP (`h_MMP = 0`) and healthy blood chemistry (`dh_q = 0`), degradation equals `k_deg_0` cleanly.

##### Part C - Exact Non-Negative Exponential Update & Hydrated Volume

```text
If ECMdegCoeff_i(t) > 0:
  ECMamt_i(t + dt) = ECMamt_i(t) * exp( -ECMdegCoeff_i(t) * dt )
                   + ( ECMsynth_i(t) / ECMdegCoeff_i(t) ) * ( 1 - exp( -ECMdegCoeff_i(t) * dt ) )
Else:
  ECMamt_i(t + dt) = ECMamt_i(t) + ECMsynth_i(t) * dt

VolECM_i(t + dt) = ECMamt_i(t + dt) * ECMspecVol_i
```

- **Why this term exists:** A naive Euler update (`ECMamt + (ECMsynth - ECMdegCoeff * ECMamt) * dt`) can overshoot below zero if MMP spikes hard inside a box (`ECMdegCoeff * dt > 1`).
- **Why this math form:** This is the exact closed-form solution to `d(ECMamt)/dt = ECMsynth - ECMdegCoeff * ECMamt` over `[t, t + dt]` (with an explicit `Else` branch preventing `0 / 0` when `ECMdegCoeff = 0`). It smoothly relaxes `ECMamt_i` toward its local steady state `ECMsynth_i / ECMdegCoeff_i` and is mathematically guaranteed to stay `>= 0` for any `dt > 0`. Multiplying dry mass by `ECMspecVol_i` accounts for both collagen fibers and their bound structural water in one step.
- **Edge case:** When synthesis stops (`ECMsynth_i = 0`) and MMP is active, `ECMamt_i` decays exponentially as `ECMamt_i(t) * exp(-ECMdegCoeff_i * dt)`, smoothly opening physical space (`phi_ecm_i -> 0`) for cell crawling (Step 12) and T-cell / CAR-T entry (Steps 18–19).

**How the parts interact:** ECM forms a two-way spatial feedback loop: fibroblasts lay down matrix that blocks cell crawling (`c_ecm_mig_s`) and immune entry (`c_ecm_T`, `c_ecm_CAR`), while invasive tumor cells and macrophages secrete MMP (amplified by core acidosis) to digest that matrix and clear a path outward.

**Symbol Intuition Table (Shared Across Equation 11.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `ecmProd_s` | A | Dry collagen/ECM synthesis rate per cell of state `s` | High for fibroblasts (builds desmoplastic stroma); `0` for non-matrix-producing states |
| `p_mmp_s` | A | MMP enzyme secretion rate per live cell of state `s` | Raises `C_MMP(t, i)` (Step 9 Cat. 3), accelerating scaffold breakdown and invasion; `0` for non-invasive states |
| `p_mmp_Mac` | A | MMP enzyme secretion rate per active macrophage | Adds macrophage-driven matrix remodeling to `C_MMP(t, i)`; `0` decouples macrophages from ECM breakdown |
| `k_deg_0` | B | Baseline spontaneous ECM turnover rate (without MMP) | Higher values lower steady-state ECM density even at `h_MMP = 0`; if `0`, ECM degrades only when MMP is present |
| `k_deg_max` | B | Peak MMP-driven ECM degradation rate at saturating `C_MMP` | Higher values let MMP-secreting cells chew through collagen rapidly; if `0`, MMP has no effect on ECM |
| `beta_deg_q` | B | Microenvironmental/drug modulation of ECM degradation (`q != MMP`) | Positive for acid (faster breakdown); negative for MMP-inhibitor drugs (protects scaffold) |
| `ECMspecVol_i` | C | Physical hydrated volume (dry scaffold + bound water) per unit dry ECM | Converts conserved dry mass `ECMamt_i` into space-occupying `VolECM_i` without double-counting `VolFluid_i` |

---

#### Equation 11.4: Interstitial Fluid Balance, Mitosis Water Draw, and Swelling Floor Cap

**Master equations:**

```text
VolFluid_i(t + dt) = VolFluid_i(t)
                   + ( netFluidEx_i(t) - cellWaterShift_i(t) - mitosisWaterRate_i(t) + deathWaterRate_i(t) ) * dt

Mitotic water draw & priority cap:
  dV_mitosis_raw_i       = ( Sum over s in Set_live of [ (Birth_i,s(t + dt) - DivParent_i,s(t + dt)) * cellSize_i,s(t) ] )
                         + ( Prolif_T_i(t) * cellSize_T + Prolif_CAR_i(t) * cellSize_CAR ) * dt
  dV_mitosis_water_req_i = f_water_div * max( 0, dV_mitosis_raw_i )
  dV_fluid_pre_i         = max( 0, VolFluid_i(t) + ( netFluidEx_i(t) + deathWaterRate_i(t) ) * dt - VolFluid_min_i )
  dV_mitosis_water_i     = min( dV_mitosis_water_req_i, dV_fluid_pre_i )
  mitosisWaterRate_i(t)  = dV_mitosis_water_i / dt

Asymmetric swelling cap (when dV_swell_req_i > dV_avail_i = dV_fluid_pre_i - dV_mitosis_water_i):
  dV_pos_i      = Sum over s with dV_i,s_raw > 0 of [ N_i,s_local(t + dt) * dV_i,s_raw ]
  dV_neg_i      = Sum over s with dV_i,s_raw < 0 of [ N_i,s_local(t + dt) * (-dV_i,s_raw) ]
  alpha_swell_i = min( 1, ( dV_avail_i + dV_neg_i ) / dV_pos_i )

  For dV_i,s_raw > 0:   cellSize_i,s(t + dt) = cellSize_i,s(t) + alpha_swell_i * dV_i,s_raw
  For dV_i,s_raw <= 0:  cellSize_i,s(t + dt) = cellSize_i,s_raw(t + dt)

cellWaterShift_i(t) = ( 1 / dt ) * Sum over s in Set_live of [ N_i,s_local(t + dt) * ( cellSize_i,s(t + dt) - cellSize_i,s(t) ) ]
```

**High-level structure:** `New free fluid = Old free fluid + (Part A: External exchange & death release) - (Part B: Capped water drawn by cell division) - (Part C: Capped net water drawn by osmotic cell swelling)`, structured so free water can never drop below its physical minimum `VolFluid_min_i`.

##### Part A - Four-Way Interstitial Fluid Volume Balance

```text
VolFluid_i(t + dt) = VolFluid_i(t)
                   + ( netFluidEx_i(t) - cellWaterShift_i(t) - mitosisWaterRate_i(t) + deathWaterRate_i(t) ) * dt
```

- **Why this term exists:** Free interstitial water is conserved physically inside the box - water entering a swelling or dividing cell must leave the free fluid, and water spilled by a shrinking or lysing dead cell must return to the free fluid.
- **Why this math form:** Sign conventions follow exact physical conservation: external inflow (`netFluidEx_i`, Step 13) and water spilled by dying cells (`deathWaterRate_i`, Eq. 11.5) *add* to free fluid; osmotic swelling (`cellWaterShift_i > 0`) and new divided cell volume (`mitosisWaterRate_i >= 0`) *subtract* from free fluid. Because Step 13's `beta_fl_i` limiter already guarantees `VolFluid_i(t) + netFluidEx_i(t) * dt >= VolFluid_min_i` and `deathWaterRate_i >= 0`, the pre-swelling budget `dV_fluid_pre_i` is guaranteed non-negative.
- **Edge case:** When cells shrink (`cellWaterShift_i < 0`), subtracting a negative rate adds released cellular water back into `VolFluid_i`.

##### Part B - Mitosis Water Uptake (`dV_mitosis_water_i`)

```text
dV_mitosis_raw_i       = ( Sum over s in Set_live of [ (Birth_i,s(t + dt) - DivParent_i,s(t + dt)) * cellSize_i,s(t) ] )
                       + ( Prolif_T_i(t) * cellSize_T + Prolif_CAR_i(t) * cellSize_CAR ) * dt
dV_mitosis_water_req_i = f_water_div * max( 0, dV_mitosis_raw_i )
dV_mitosis_water_i     = min( dV_mitosis_water_req_i, dV_fluid_pre_i )
```

- **Why this term exists:** When 1 parent divides into 2 full-sized daughters (or when T cells / CAR-T cells proliferate locally), one extra cell's worth of physical volume is created. Without deducting its water fraction from `VolFluid_i`, mitosis would manufacture water out of nothing.
- **Why this math form:** Subtracting `DivParent_i,s` from `Birth_i,s` counts only the *net* new cell volume (`2 daughters - 1 parent = +1 cell`), multiplied by the water fraction `f_water_div in (0, 1]` (`1` for strict local water conservation; `~0.7-0.8` when dry biomass accretion from nutrients is treated separately). Capping at `dV_fluid_pre_i` ensures even a sudden stochastic burst of divisions can never drain `VolFluid_i` below `VolFluid_min_i`.
- **Edge case:** Because `VolFluid_i` is bounded below by `VolFluid_min_i`, any leftover free water `dV_avail_i = dV_fluid_pre_i - dV_mitosis_water_i >= 0` is handed cleanly to Part C.

##### Part C - Asymmetric Osmotic Swelling Cap (`alpha_swell_i`)

```text
dV_pos_i      = Sum over s with dV_i,s_raw > 0 of [ N_i,s_local(t + dt) * dV_i,s_raw ]
dV_neg_i      = Sum over s with dV_i,s_raw < 0 of [ N_i,s_local(t + dt) * (-dV_i,s_raw) ]
alpha_swell_i = min( 1, ( dV_avail_i + dV_neg_i ) / dV_pos_i )
```

- **Why this term exists:** If many cells try to swell simultaneously inside a tightly packed box with very little free water left, unconstrained swelling would pull `VolFluid_i(t + dt)` negative.
- **Why this math form:**
  - *Why scale ONLY swelling states (`dV_i,s_raw > 0`):* Shrinking cells (`dV_i,s_raw < 0`) are *donating* water `dV_neg_i` back to the free fluid, which actually *helps* other cells swell. Therefore, shrinking states run unthrottled while swelling states share the combined pool `dV_avail_i + dV_neg_i` proportionally via `alpha_swell_i`.
  - *Zero division-by-zero guarantee:* This capping branch only triggers when `dV_swell_req_i = dV_pos_i - dV_neg_i > dV_avail_i >= 0`, which strictly implies `dV_pos_i > dV_avail_i + dV_neg_i >= 0` - so `dV_pos_i` is strictly positive and `alpha_swell_i` lies strictly in `[0, 1)`.
  - *Exact lower-bound closure:* Plugging the capped sizes back into `cellWaterShift_i * dt` yields `alpha_swell_i * dV_pos_i - dV_neg_i = dV_avail_i`, which sets `VolFluid_i(t + dt) = VolFluid_min_i` exactly (never below).
- **Edge case:** In well-hydrated boxes (`dV_swell_req_i <= dV_avail_i`), capping never activates (`alpha_swell_i = 1`) and every cell hits its unconstrained `cellSize_i,s_raw`.

**How the parts interact:** Together with Step 13's `beta_fl_i` outflow limiter, Parts A–C form a mathematically airtight positivity proof: external fluid drainage can never breach `VolFluid_min_i`, mitosis draw can never breach `VolFluid_min_i`, and osmotic swelling can never breach `VolFluid_min_i` - all while conserving every drop of intracellular and interstitial water.

**Symbol Intuition Table (Shared Across Equation 11.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `VolFluid_min_i` | A, B | Minimum non-drainable free interstitial water floor in box `i` | Higher floor protects minimum hydration space and lowers available water `dV_fluid_pre_i`; `0` allows full drainage |
| `f_water_div` | B | Fraction of newly divided cell volume drawn from free interstitial water | `1` enforces strict local volume conservation; `0.7-0.8` leaves `20-30%` for dry biomass accretion |
| `dV_fluid_pre_i` | B | Free interstitial water available above `VolFluid_min_i` before mitosis and swelling | Higher values leave more budget for division and swelling; at `0`, mitotic water draw caps at `0` and no extra net fluid is available |
| `dV_avail_i` | B, C | Remaining free water available for osmotic swelling after deducting `dV_mitosis_water_i` | Higher values allow more unconstrained swelling; at `0`, cells cannot draw extra net water (only water donated by shrinking cells `dV_neg_i`) |
| `dV_pos_i` | C | Total water volume requested by swelling cell states (`dV_i,s_raw > 0`) | Larger values lower `alpha_swell_i` once total demand exceeds `dV_avail_i + dV_neg_i`; at `0`, no states are swelling so capping never triggers |
| `dV_neg_i` | C | Total water volume donated back to free fluid by shrinking cell states (`dV_i,s_raw < 0`) | Larger values raise `alpha_swell_i`, letting swelling states recycle water released by shrinking neighbors; at `0`, swelling relies solely on `dV_avail_i` |
| `alpha_swell_i` | C | Proportional throttling factor applied exclusively to swelling cell states | `1` means unconstrained swelling; `0` freezes swelling completely while still allowing shrinkage |

---

#### Equation 11.5: Death-Mode Solid Debris and Water Release Split (`VolDead_inflow_i`, `deathWaterRate_i`)

```text
VolDead_inflow_i(t + dt) = Sum over s in Set_live, mode of
                           [ gamma_debris(s, mode) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]

deathWaterRate_i(t)      = ( 1 / dt ) * Sum over s in Set_live, mode of
                           [ ( 1 - gamma_debris(s, mode) ) * TrueDeath_i,s(t + dt, mode) * cellSize_i,s(t) ]
```

**Core idea:** When a cell truly dies, its pre-death physical volume splits cleanly into two pieces that sum back to `100%`: solid uncleared carcass (`VolDead_inflow_i`) plus intracellular water spilled back into the interstitial fluid (`deathWaterRate_i * dt`).

**Why it is shaped this way:**
- **Using `TrueDeath_i,s` strictly (excluding dividing parents):** In Step 8, a dividing parent disappears from its old state to make two daughters - it did *not* die. Using `TrueDeath_i,s` guarantees dividing cells never create fake dead debris or release lysis water.
- **Pathway-specific fraction `gamma_debris(s, mode) in (0, 1]`:** Different death pathways leave very different debris footprints. Neat **apoptosis** condenses into compact apoptotic bodies (`gamma_debris ~ 0.45-0.70`), whereas messy **necrosis** ruptures the plasma membrane and dumps most of its intracellular water out immediately (`gamma_debris ~ 0.25-0.40`). Any pre-death necrotic swelling is already accounted for inside `cellSize_i,s(t)` while the cell was still alive, so `gamma_debris` never needs to exceed `1`.
- **Exact instantaneous volume conservation:** Adding `VolDead_inflow_i + deathWaterRate_i * dt` cancels `gamma_debris` and `(1 - gamma_debris)`, giving `Sum over s, mode of TrueDeath_i,s * cellSize_i,s(t)` identically - zero volume is created or lost at the instant of death, and `deathWaterRate_i >= 0` strictly (never threatens `VolFluid_min_i`).

**Extreme-case checks:**
- *Simpler first-order mode (`gamma_debris = 1`):* `deathWaterRate_i = 0` and the entire dead cell volume enters `VolDead_i` until cleared.
- *Massive sudden necrosis (e.g., cryoablation in Step 20b):* Low `gamma_debris(ablation_necrosis)` immediately floods `VolFluid_i` with released water (`deathWaterRate_i`), spiking local fluid pressure `P_fluid_i` and edema just like real clinical ablation.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `TrueDeath_i,s(t + dt, mode)` | Integer count of state `s` cells that truly died via pathway `mode` | Scales both debris buildup and water release linearly; excludes dividing parent cells |
| `cellSize_i,s(t)` | Pre-death physical volume of state `s` in box `i` | Swollen pre-necrotic cells deposit proportionally more debris and water on rupture |
| `gamma_debris(s, mode)` | Fraction of dead cell volume remaining as solid uncleared debris | Closer to `1` packs more solid debris into `VolDead_i`; closer to `0` spills more water into `VolFluid_i` |
| `VolDead_inflow_i` | New solid debris volume entering `VolDead_i` from cells dying in `[t, t + dt]` | Raises `VolDead_i` and solid packing `phi_solid_i`; together with `deathWaterRate_i * dt`, equals exact pre-death cell volume (`0` if no deaths) |
| `deathWaterRate_i` | Rate of intracellular water spilled into free fluid `VolFluid_i` by dying cells | Boosts `VolFluid_i` and local fluid pressure (edema) during necrotic bursts; `0` if no deaths or `gamma_debris = 1` |

---

#### Equation 11.6: Macrophage Dynamics (`dMac_i / dt`) and Saturable Debris Clearance (`k_phag_i`, `VolDead_i`)

**Master equations:**

```text
phi_dead_i(t) = VolDead_i(t) / V_geom_i

d_Mac_chemo(C_vec_i(t)) = max( 0, Sum over q in Set_sub of [ Add_Mac_q * h_Mac_q(t, i) ]
                                  + Sum over q < r in Set_sub of [ Add_Mac_int_q,r * h_Mac_q(t, i) * h_Mac_r(t, i) ] )

dMac_i / dt = s_Mac_i * ( W_marrow(t) / W_marrow0 ) * V_geom_i
              * ( 1 + eta_Mac * ( phi_dead_i(t) / (phi_rec_Mac + phi_dead_i(t)) ) + eta_Mac_lys * h_lysis(t, i) )
            - ( d_Mac0 + d_Mac_chemo(C_vec_i(t)) ) * Mac_i(t)

k_phag_i(t)  = ( c_phag * Mac_i(t) ) / ( phi_m50 * V_geom_i + VolDead_i(t) )
k_clear_i(t) = k_auto_i + k_phag_i(t)

VolDead_i(t + dt) = VolDead_i(t) * exp( -k_clear_i(t) * dt ) + VolDead_inflow_i(t + dt)
```

**High-level structure:** Blood supplies cleanup macrophages scaled by bone-marrow health and dead-tissue alarms while chemotherapy suppresses them (Part A); those macrophages eat dead debris at a speed-limited Michaelis-Menten rate (Part B); and an exact exponential update clears old debris while adding new deaths without ever going negative (Part C).

##### Part A - Macrophage Recruitment, Marrow Coupling, and Chemo Suppression (`dMac_i / dt`)

```text
dMac_i / dt = s_Mac_i * ( W_marrow(t) / W_marrow0 ) * V_geom_i
              * ( 1 + eta_Mac * ( phi_dead_i(t) / (phi_rec_Mac + phi_dead_i(t)) ) + eta_Mac_lys * h_lysis(t, i) )
            - ( d_Mac0 + d_Mac_chemo(C_vec_i(t)) ) * Mac_i(t)
```

- **Why this term exists:** Cleanup macrophages (`Mac_i`) must arrive from the bloodstream when tumor cells die, but severe chemotherapy hits them twice: by suppressing bone-marrow monocyte supply (`W_marrow / W_marrow0`, Step 15a) and by directly killing local tissue macrophages (`d_Mac_chemo`).
- **Why this math form:**
  - *`s_Mac_i * V_geom_i` with dimensionless `phi_dead_i`:* Making influx proportional to `V_geom_i` and recruitment a function of the volume fraction `phi_dead_i = VolDead_i / V_geom_i` guarantees exact **octree invariance** - splitting 1 box into 8 divides `Mac_i` and its influx cleanly by 8 with zero change in macrophage density.
  - *Saturating recruitment `phi_dead_i / (phi_rec_Mac + phi_dead_i)` plus `eta_Mac_lys * h_lysis`:* Captures both local dead-debris sensing and fast-diffusing DAMP/chemokine recruitment (Step 17c) without letting recruitment explode to infinity.
  - *Additive chemo loss `-(d_Mac0 + d_Mac_chemo) * Mac_i`:* Keeps `Mac_i >= 0` strictly and includes optional 2-way drug synergy/antagonism (`max(0, ...)`) matching Step 7.
- **Edge case:** During deep chemo-induced neutropenia (`W_marrow -> 0`) plus high local chemo (`d_Mac_chemo` large), `Mac_i` collapses and dead cores linger uncleared until marrow recovers.

##### Part B - Scale-Invariant Saturable Phagocytosis (`k_phag_i`)

```text
k_phag_i(t) = ( c_phag * Mac_i(t) ) / ( phi_m50 * V_geom_i + VolDead_i(t) )
            = ( c_phag * ( Mac_i(t) / V_geom_i ) ) / ( phi_m50 + phi_dead_i(t) )
```

- **Why this term exists:** Macrophages are physical garbage trucks with a finite eating capacity (`c_phag` volume per macrophage per unit time). After a huge chemo kill or thermal ablation, a small number of macrophages cannot instantaneously digest millions of dead cells.
- **Why this math form:**
  - *Why `VolDead_i` sits in the denominator:* Total phagocytic volume cleared per unit time is `k_phag_i * VolDead_i = (c_phag * Mac_i * VolDead_i) / (phi_m50 * V_geom_i + VolDead_i)`. Dividing by `VolDead_i` gives the fractional rate `k_phag_i`. When debris is huge (`VolDead_i >> phi_m50 * V_geom_i`), `VolDead_i` cancels out of `k_phag_i * VolDead_i`, capping total clearance strictly at `c_phag * Mac_i` so dead cores realistically pile up.
  - *Why `phi_m50 * V_geom_i` instead of a plain constant `K_m`:* Factoring `V_geom_i` out of numerator and denominator turns `k_phag_i` purely into a function of intensive densities (`Mac_i / V_geom_i` and `phi_dead_i`), guaranteeing that splitting or merging octree boxes never alters how fast debris clears.
- **Edge case:** When debris is small (`phi_dead_i << phi_m50`), `k_phag_i` simplifies cleanly to `(c_phag / phi_m50) * (Mac_i / V_geom_i)` - first-order clearance proportional to macrophage density.

##### Part C - Parallel Clearance and Exact Non-Negative Debris Update (`VolDead_i`)

```text
k_clear_i(t)      = k_auto_i + k_phag_i(t)
VolDead_i(t + dt) = VolDead_i(t) * exp( -k_clear_i(t) * dt ) + VolDead_inflow_i(t + dt)
```

- **Why this term exists:** Even if macrophages are completely wiped out (`Mac_i = 0`), dead debris still breaks down slowly via passive enzymatic autolysis and drainage (`k_auto_i`).
- **Why this math form:** Adding independent parallel clearance pathways (`k_auto_i + k_phag_i`) inside `exp(-k_clear_i * dt)` guarantees `VolDead_i(t + dt) >= 0` strictly for any `dt`, while adding `VolDead_inflow_i(t + dt)` appends the newly dead carcasses created at the end of the current step's Markov draw.
- **Edge case:** In an avascular hypoxic core (`k_auto_i ~ 0`, `s_Mac_i ~ 0`), `k_clear_i -> 0` and `VolDead_i` accumulates into a persistent necrotic core that continues occupying physical space (`phi_solid_i`) and generating solid pressure (`P_solid_i`).

**How the parts interact:** Parts A, B, and C couple systemic organ toxicity (`W_marrow`), local drug levels (`d_Mac_chemo`), and spatial mechanics (`VolDead_i` inside `phi_solid_i`): heavy chemo kills tumor cells and fills `VolDead_i`, but simultaneously suppresses marrow and macrophages - delaying debris clearance and tumor shrinkage on MRI until after the treatment cycle eases. Meanwhile, surviving `Mac_i` also feed MMP secretion (Eq. 11.3), antigen presentation (`Ag_tot`, Step 18), and CRS IL-6 amplification (Step 16).

**Symbol Intuition Table (Shared Across Equation 11.6)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `s_Mac_i` | A | Baseline macrophage vascular influx per unit grid volume | High in well-perfused `Set_Nc`, low/near `0` in hypoxic `Set_Np`; `0` blocks new blood macrophages |
| `W_marrow(t) / W_marrow0` | A | Normalized bone-marrow output from Friberg model (Step 15a) | Drops during myelosuppression, directly slowing macrophage replenishment in the tumor |
| `eta_Mac` | A | Maximum fold-increase in macrophage recruitment driven by dead debris | Larger `eta_Mac` pulls more cleanup macrophages in as `phi_dead_i` rises; `0` turns off debris-driven recruitment |
| `phi_rec_Mac` | A | Half-maximal debris volume fraction for macrophage recruitment | Smaller `phi_rec_Mac` triggers strong macrophage recruitment at lower debris loads; higher values delay the surge |
| `eta_Mac_lys` | A | Maximum fold-increase in macrophage recruitment driven by `h_lysis` | Larger `eta_Mac_lys` boosts macrophage arrival around necrotic/SASP lysis signals; `0` ignores `h_lysis` |
| `d_Mac0` | A | Natural baseline turnover / death rate of local tissue macrophages | Higher `d_Mac0` lowers steady-state `Mac_i` even without chemotherapy |
| `d_Mac_chemo` | A | Local chemotherapy-induced macrophage killing rate | Higher `d_Mac_chemo` depletes local `Mac_i`, slowing phagocytosis and weakening antigen presentation; `0` without cytotoxic drugs |
| `c_phag` | B | Maximum dead-debris volume cleared per macrophage per unit time | Higher `c_phag` clears dead cores faster; `0` disables macrophage phagocytosis completely |
| `phi_m50` | B | Half-saturation debris volume fraction for macrophage phagocytosis | Smaller `phi_m50` means macrophages hit their max eating speed (`c_phag * Mac_i`) at lower debris loads |
| `k_auto_i` | C | Passive non-macrophage autolysis and drainage rate | Provides slow baseline debris clearance even when `Mac_i = 0`; low in poorly perfused cores |

---

### Intuition for Step 12: Mechanical Crowding, Solid Pressure, and Cell Migration

*[<- Back to Step 12 Equations](#step-12-mechanical-crowding-solid-pressure-and-cell-migration)*

---

#### Equation 12.1: Solid Packing Fraction and Mechanical Contact Inhibition (`phi_solid_i`, `phi_crowd_i`, `phi_crowd_imm_i`)

**Master equations:**

```text
phi_solid_i(t)     = ( VolCell_i(t) + VolECM_i(t) + VolDead_i(t) + VolOther_i(t) ) / V_geom_i
                   = ( V_phys_i(t) - VolFluid_i(t) ) / V_geom_i

phi_crowd_i(s, t)  = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd(s) )
phi_crowd_imm_i(t) = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd_imm )
```

**High-level structure:** Measure how much of fixed box `i` is physically filled by non-water solid components (Part A), then convert that packing fraction into a smooth `[0, 1]` mechanical brake that shuts down cell division before the box overflows (Part B).

##### Part A - Local Solid Volume Fraction (`phi_solid_i`)

```text
phi_solid_i(t) = ( VolCell_i(t) + VolECM_i(t) + VolDead_i(t) + VolOther_i(t) ) / V_geom_i
               = ( V_phys_i(t) - VolFluid_i(t) ) / V_geom_i
```

- **Why this term exists:** Cells do not compete for space only with other live cancer cells - dense collagen fibers (`VolECM_i`), uncleared dead carcasses (`VolDead_i`), immune cells (inside `VolCell_i`), and blood-vessel lumens (`VolOther_i`) all occupy physical room. Free interstitial water (`VolFluid_i`) can be displaced out of the box, so it is excluded from solid crowding.
- **Why this math form:** Dividing by fixed geometric box volume `V_geom_i` makes `phi_solid_i` dimensionless and **octree scale-invariant**: splitting 1 box into 8 divides both solid volumes and `V_geom_i` by 8, leaving crowding completely unchanged. Bounding the ceiling by `phi_max_i <= 1 - VolFluid_min_i / V_geom_i` guarantees that solid packing always leaves room for the minimum hydration floor from Step 11.
- **Edge case:** Because fixed Eulerian boxes can temporarily be overstuffed before pressure pushes cells out, `phi_solid_i(t)` can momentarily exceed `phi_max_i` (which is why Part B needs `max(0, ...)`).

##### Part B - State-Specific Contact Inhibition Factor (`phi_crowd_i`, `phi_crowd_imm_i`)

```text
phi_crowd_i(s, t)  = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd(s) )
phi_crowd_imm_i(t) = max( 0, 1 - ( phi_solid_i(t) / phi_max_i )^m_crowd_imm )
```

- **Why this term exists:** Oxygen and glucose (Step 9) capture *metabolic* crowding (starvation), but even in a well-perfused box (`Set_Nc`) with unlimited oxygen and nutrients, cells must stop dividing when physically pressed on all sides (contact inhibition).
- **Why this math form:** Raising `phi_solid_i / phi_max_i` to exponent `m_crowd(s) > 0` generalizes classic logistic crowding (`m_crowd = 1`).
  - *Cancer vs. healthy control:* Healthy resident cells (`Set_healthy`) take a smaller `m_crowd(s)` (or tighter ceiling `phi_max_healthy`), keeping normal tissue quietly parked in `G0` unless neighboring tissue is injured or cleared. Cancer clones take a larger `m_crowd(s) > 1`, meaning they ignore crowding until packing gets very close to `phi_max_i` - directly capturing cancer's hallmark loss of contact inhibition.
  - *`max(0, ...)` clamp:* Prevents division hazards (Step 7c) or immune proliferation (`Prolif_T_i`, `Prolif_CAR_i` in Steps 18–19) from ever turning negative if a box is temporarily overstuffed (`phi_solid_i > phi_max_i`).
- **Edge case:** In an empty box (`phi_solid_i = 0`), `phi_crowd_i = 1` (zero mechanical brake); at or above maximum packing (`phi_solid_i >= phi_max_i`), `phi_crowd_i = 0` (division and `G0 -> G1 -> S` entry halt completely).

**How the parts interact:** `phi_solid_i` links Step 11's five-phase volume bookkeeping straight back into Step 7's Markov clock and Steps 18–19's immune expansion. Because dead debris (`VolDead_i`) sits inside `phi_solid_i`, a dense uncleared necrotic core physically suppresses regrowth until macrophages clear the debris and free up space.

**Symbol Intuition Table (Shared Across Equation 12.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `phi_solid_i(t)` | A, B | Fraction of box `i` occupied by non-fluid solid matter | Rising toward `phi_max_i` drives `phi_crowd_i -> 0` and raises solid pressure (Eq. 12.2) |
| `phi_max_i` | B | Maximum physical solid packing fraction (typically `0.80-0.85`) | Higher ceiling lets more cells/ECM pack into a box before division shuts down |
| `m_crowd(s)` | B | Sharpness of contact inhibition for integer cell state `s` | Larger `m_crowd(s)` keeps `phi_crowd_i` near `1` until the box is almost full (aggressive cancer); `m_crowd(s) = 1` is linear logistic slowdown |
| `m_crowd_imm` | B | Sharpness of contact inhibition for local immune proliferation | Larger `m_crowd_imm` lets T cells and CAR-T cells keep dividing in more tightly packed boxes (`phi_crowd_imm_i`); `m_crowd_imm = 1` is linear logistic slowdown |
| `phi_crowd_i(s, t)` | B | Dimensionless division/cycle-entry throttle fed into Step 7c | `1` = free division; `0` = complete mechanical arrest in `G0`/before mitosis |

---

#### Equation 12.2: Local Solid Mechanical Pressure (`P_solid_i`)

```text
P_solid_i(t) = K_solid * max( 0, phi_solid_i(t) - phi_0 )^gamma_p
```

**Core idea:** Once solid tissue inside a box is packed tighter than its relaxed resting density (`phi_0`), compressed cells and collagen push back elastically, generating solid mechanical pressure that drives outward tumor expansion.

**Why it is shaped this way:**
- **`max(0, phi_solid_i - phi_0)`:** Below the stress-free packing threshold `phi_0`, cells are not squeezed against each other, so solid compression stress is strictly `0` (no fake negative tension pulling cells apart).
- **Power law `^gamma_p` (`gamma_p >= 1`):** Biological tissues stiffen nonlinearly as they compress - a little extra packing above `phi_0` creates gentle pressure, whereas approaching full packing (`phi_solid_i -> phi_max_i`) causes pressure to spike steeply and strongly shove excess cells into neighboring boxes.
- **Resting pressure trick (`phi_0` slightly below normal healthy packing):** Setting `phi_0` just below normal healthy tissue density gives surrounding healthy margin boxes a small baseline resting pressure (`P_solid > 0`). When therapy kills tumor cells and clears debris inside the tumor (`phi_solid_i` drops below `phi_0`), `P_solid_tumor` falls below `P_solid_healthy` - so healthy surrounding tissue naturally relaxes inward to close the space instead of leaving a permanent hollow gap.
- **Separate from `P_fluid_i` (Step 13):** `P_solid_i` tracks solid-on-solid squeezing (pushing cells via `r_push_ij,s`), whereas `P_fluid_i` tracks total-volume hydrostatic pressure (driving interstitial water via Darcy flow). Both `VolECM_i` and `VolDead_i` contribute to `P_solid_i` while remaining anchored/stationary inside their boxes.

**Extreme-case checks:**
- *When `phi_solid_i <= phi_0` (sparse or cleared cavity):* `P_solid_i = 0` - box cannot push cells out, and becomes a sink that higher-pressure neighbors push cells into.
- *When `K_solid` is very large:* Tissue behaves almost incompressibly; even tiny overpacking above `phi_0` generates strong outward pushing (also tightening the explicit CFL timestep bound in Step 13).

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `K_solid` | Effective solid tissue elastic stiffness | Higher stiffness generates stronger pushing pressure for the same amount of overpacking; `0` disables solid pressure |
| `phi_0` | Stress-free solid packing threshold (`0 <= phi_0 < phi_max_i`) | Lower `phi_0` turns on resting solid pressure earlier; setting it slightly below normal tissue packing enables healthy tissue inward relaxation |
| `gamma_p` | Nonlinear stiffening exponent (`>= 1`) | `1` is linear Hookean pressure; `> 1` makes pressure gentle near `phi_0` and very stiff when tightly jammed |
| `P_solid_i(t)` | Local solid compressive pressure inside box `i` | Differences `P_solid_i - P_solid_j` directly drive bulk mechanical cell advection (Eq. 12.3) |

---

#### Equation 12.3: Inter-Grid Cell Transport Rate - Active Crawling vs. Mechanical Pushing (`r_mig_ij,s`)

**Master equations:**

```text
r_mig_ij,s(t)   = r_crawl_ij,s(t) + r_push_ij,s(t)

r_crawl_ij,s(t) = ( D_mot_s * Area_ij / ( V_geom_i * d_ij ) ) * Suit_ij,s(t)
Suit_ij,s(t)    = max( 0, 1 - ( phi_solid_j(t) / phi_max_j )^m_mig )
                * exp( -c_ecm_mig_s * phi_ecm_ij(t) )
                * exp( Sum over q in Set_sub of [ chi_mig_s,q * ( h_q(t, j) - h_q(t, i) ) ] )

r_push_ij,s(t)  = ( mu_adv_s * Area_ij / ( V_geom_i * d_ij ) ) * max( 0, P_solid_i(t) - P_solid_j(t) )
```

*(with face-average ECM density `phi_ecm_ij(t) = 0.5 * ( VolECM_i(t) / V_geom_i + VolECM_j(t) / V_geom_j )`, and optional ECM pushing hindrance `exp( -c_ecm_adv * phi_ecm_ij(t) )` scaling `mu_adv_s`)*

**High-level structure:** `Total per-cell exit rate from box i to neighbor j = (Part A: Active self-propelled crawling guided by space, ECM, and chemicals) + (Part B: Passive one-way bulk pushing down a solid-pressure gradient)`. Both parts share exact finite-volume geometry scaling (`Area_ij / (V_geom_i * d_ij)`) so transport speed has exact units of `1 / time` across any octree box size.

##### Part A - Active Crawling and Neighbor Suitability (`r_crawl_ij,s`, `Suit_ij,s`)

```text
r_crawl_ij,s(t) = ( D_mot_s * Area_ij / ( V_geom_i * d_ij ) ) * Suit_ij,s(t)
Suit_ij,s(t)    = max( 0, 1 - ( phi_solid_j(t) / phi_max_j )^m_mig )
                * exp( -c_ecm_mig_s * phi_ecm_ij(t) )
                * exp( Sum over q in Set_sub of [ chi_mig_s,q * ( h_q(t, j) - h_q(t, i) ) ] )
```

- **Why this term exists:** Invasive cancer clones actively crawl into surrounding healthy margin boxes even without high pressure, seeking oxygen/nutrients or fleeing toxic/acidic cores - while physical space limits and dense collagen walls slow them down.
- **Why this math form:**
  - *Geometry factor `D_mot_s * Area_ij / (V_geom_i * d_ij)`:* Matches the exact 3D finite-volume diffusion discretization (`(length^2 / time) * area / (volume * length) = 1 / time`). A cell leaves faster through a larger shared face (`Area_ij`) or out of a smaller box (`V_geom_i`), and slower when box centers are farther apart (`d_ij`).
  - *Destination space factor `max(0, 1 - (phi_solid_j / phi_max_j)^m_mig)`:* Stops cells from actively crawling into a neighbor box `j` that is already packed full.
  - *ECM physical barrier `exp(-c_ecm_mig_s * phi_ecm_ij)`:* Dense collagen across the face acts as a porous mesh that slows crawling exponentially while staying strictly positive. When invasive clones secrete MMP (Eq. 11.3), `phi_ecm_ij` drops and `exp(-c_ecm_mig_s * phi_ecm_ij)` rises - directly linking matrix digestion to faster invasion.
  - *Chemotaxis bias `exp(Sum chi_mig_s,q * (h_q(j) - h_q(i)))`:* Uses bounded Hill differences `(h_q(j) - h_q(i)) in [-1, 1]` inside `exp(...)` so crawling stays strictly positive in all directions while biasing movement toward higher oxygen/nutrients (`chi > 0`) or away from high acid/toxins (`chi < 0`).
- **Edge case:** For immobile cell states (`D_mot_s = 0`), active crawling shuts off (`r_crawl_ij,s = 0`), yet those cells can still be physically shoved outward by Part B when pressure builds.

##### Part B - Mechanical Solid-Pressure Pushing / Advection (`r_push_ij,s`)

```text
r_push_ij,s(t) = ( mu_adv_s * Area_ij / ( V_geom_i * d_ij ) ) * max( 0, P_solid_i(t) - P_solid_j(t) )
```

- **Why this term exists:** Solid tumors expand mostly because dividing cells physically shove neighbors outward (Darcy bulk advection), not just because individual cells crawl. Without `r_push_ij,s`, rapidly dividing non-motile cells in a well-perfused rim would stay trapped in their home box forever.
- **Why this math form:**
  - *Darcy bulk flow geometry:* Pressure gradient across the face is `(P_solid_i - P_solid_j) / d_ij`, multiplied by mechanical mobility `mu_adv_s` and face-to-volume ratio `Area_ij / V_geom_i` - giving exact units of `1 / time` consistent with finite-volume continuum mixture mechanics.
  - *Strictly one-way `max(0, P_solid_i - P_solid_j)`:* Mechanical pushing only moves cells **down** a pressure hill (from higher pressure `i` to lower pressure `j`), never uphill.
  - *Optional `exp(-c_ecm_adv * phi_ecm_ij)`:* Lets stiff fibrotic stroma resist bulk pushing in addition to active crawling.
- **Edge case:** When box `i` and neighbor `j` sit at equal pressure (`P_solid_i = P_solid_j`), pushing stops identically (`r_push_ij,s = 0`).

**How the parts interact:** Adding `r_crawl_ij,s + r_push_ij,s` lets two distinct clinical invasion behaviors emerge naturally from one equation: a cohesive non-invasive tumor (`D_mot_s ~ 0`, `mu_adv_s > 0`) expands smoothly outward like an inflating sphere driven by internal division pressure, whereas an invasive MMP-secreting clone (`D_mot_s > 0`, high `p_mmp_s`) digests ECM ahead of the rim and actively infiltrates healthy margin boxes even at low pressure.

**Symbol Intuition Table (Shared Across Equation 12.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Area_ij / (V_geom_i * d_ij)` | A, B | Finite-volume geometric transport factor (`1 / length^2`) | Scales up by `4x` every time a box splits 1-to-8 (`d_ij` halves), keeping macroscopic travel speed invariant across octree levels |
| `D_mot_s` | A | Intrinsic active crawling diffusivity of cell state `s` | Higher values make state `s` invade faster; `0` means non-crawling cells (move only when pushed) |
| `m_mig` | A | Sensitivity of crawling cells to crowding in destination box `j` | Higher `m_mig` lets cells keep crawling into nearly full neighbors; stops at `phi_solid_j >= phi_max_j` |
| `c_ecm_mig_s` | A | Physical collagen/ECM hindrance slowing active crawling of state `s` | Higher values trap crawling cells behind dense stroma until MMP degrades `phi_ecm_ij`; `0` removes matrix hindrance on crawling |
| `c_ecm_adv` | B | Optional physical collagen/ECM resistance slowing bulk solid-pressure pushing | Higher values resist pressure-driven pushing through stiff fibrotic stroma until MMP degrades `phi_ecm_ij`; `0` removes matrix hindrance on pushing |
| `chi_mig_s,q` | A | Chemotactic bias toward (`> 0`) or away from (`< 0`) substance `q` | Larger magnitude steers crawling strongly along chemical gradients; `0` gives undirected random motility |
| `mu_adv_s` | B | Mechanical Darcy mobility under solid pressure differences | Higher values relieve overpacking faster by pushing cells out; `0` anchors cells in place |

---

#### Equation 12.4: Competing-Risks Migration Probabilities and Stochastic Flux Draws (`p_mig_i,s`, `p_mig_ij,s`, `F_mig_i_to_j,s`)

**Master equations:**

```text
Continuous-time competing-risks form (with R_mig_i,s(u) = Sum over j in Nbr_i(t) of r_mig_ij,s(u)):
  tau_mig_i,s(t) = Integral from u = t to t + dt of R_mig_i,s(u) du
  p_mig_i,s(t)   = 1 - exp( -tau_mig_i,s(t) )
  p_mig_ij,s(t)  = [ Integral from u = t to t + dt of ( r_mig_ij,s(u) * exp( -Integral from v = t to u of R_mig_i,s(v) dv ) ) du ]
                   / p_mig_i,s(t)

Quasi-static closed form (holding r_mig_ij,s(t) constant over small dt):
  p_mig_i,s(t)   = 1 - exp( -R_mig_i,s(t) * dt )
  p_mig_ij,s(t)  = r_mig_ij,s(t) / R_mig_i,s(t)        (guarded: if R_mig_i,s = 0, set p_mig_i,s = 0 and F_mig_out = 0)

Stochastic integer transport draws:
  F_mig_out_i,s(t) ~ Binomial( N_i,s_local(t + dt), p_mig_i,s(t) )
  ( F_mig_i_to_j,s(t) : j in Nbr_i(t) ) ~ Multinomial( F_mig_out_i,s(t), ( p_mig_ij,s(t) : j in Nbr_i(t) ) )
```

**High-level structure:** Use the exact same continuous-time competing-risks clock from Step 7 to turn neighbor exit rates into bounded exit probabilities (Part A), then draw exact integer migrating cell counts in two fast stages so rare clones keep full stochasticity without ever sending out negative or fractional cells (Part B).

##### Part A - Competing-Risks Exit Probability and Neighbor Choice (`p_mig_i,s`, `p_mig_ij,s`)

```text
p_mig_i,s(t)  = 1 - exp( -R_mig_i,s(t) * dt )
p_mig_ij,s(t) = r_mig_ij,s(t) / R_mig_i,s(t)
```

- **Why this term exists:** A naive linear approximation (`p_mig_ij = r_mig_ij * dt`) can easily sum above `1` when a box splits finely (`Area_ij / (V_geom_i * d_ij)` jumps 4x) or pressure spikes, trying to move more than `100%` of the cells out of box `i`.
- **Why this math form:** Treating every neighbor face `j in Nbr_i(t)` as a competing Poisson alarm clock with total exit speed `R_mig_i,s = Sum_j r_mig_ij,s` guarantees `p_mig_i,s = 1 - exp(-R_mig_i,s * dt)` stays strictly inside `[0, 1)` for any rate and any `dt`, while `p_mig_ij,s` automatically sums to `1` across all neighbors `j`. Under small `dt` (where `r_mig_ij,s` is held constant across the transport step), the competing-risks integral collapses identically to the simple ratio `r_mig_ij,s / R_mig_i,s`.
- **Edge case:** Whenever `R_mig_i,s = 0` (for example, an immobile state in a low-pressure box), the explicit zero-rate guard sets `p_mig_i,s = 0` and `F_mig_out_i,s = 0`, cleanly avoiding `0 / 0` inside `p_mig_ij,s`.

##### Part B - Two-Stage Binomial / Multinomial Integer Transport (`F_mig_out_i,s`, `F_mig_i_to_j,s`)

```text
F_mig_out_i,s(t) ~ Binomial( N_i,s_local(t + dt), p_mig_i,s(t) )
( F_mig_i_to_j,s(t) : j in Nbr_i(t) ) ~ Multinomial( F_mig_out_i,s(t), ( p_mig_ij,s(t) : j in Nbr_i(t) ) )
```

- **Why this term exists:** Deterministic continuum migration produces tiny fractional leaks (like `0.003` resistant cancer cells entering a healthy margin box), which artificially seeds new tumor fronts everywhere. Stochastic integer draws preserve realistic discrete invasion thresholds when clone counts are small.
- **Why this math form:** First drawing how many cells leave box `i` (`F_mig_out_i,s <= N_i,s_local`) via Binomial, then partitioning those exact `F_mig_out_i,s` leavers across faces via Multinomial, guarantees:
  1. Box `i` can **never** go negative (`F_mig_out_i,s <= N_i,s_local` strictly).
  2. Every single cell leaving `i` lands in exactly one neighbor `j` (`Sum_j F_mig_i_to_j,s = F_mig_out_i,s`, exact integer conservation).
  3. Millions of identical cells move in two constant-time draws, matching Step 8's scalability.
- **Edge case:** When `N_i,s_local` is huge (millions of cells), the Binomial/Multinomial draws concentrate tightly around their deterministic finite-volume PDE mean; when `N_i,s_local = 1` (a lone resistant survivor), that cell either stays or hops wholly into one neighbor box.

**How the parts interact:** Parts A and B keep spatial cell transport mathematically parallel to Step 7 and Step 8's local Markov layer - exact competing-risks probabilities feeding fast Binomial/Multinomial draws - while obeying Step 13's CFL sub-step bound (`dt_sub`) so high-pressure boxes never overshoot into checkerboard oscillations.

**Symbol Intuition Table (Shared Across Equation 12.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `R_mig_i,s(t)` | A | Summed out-migration rate of state `s` across all faces of box `i` | Higher total rate raises `p_mig_i,s` toward `1`; if `0`, zero-rate guard sets `F_mig_out = 0` |
| `p_mig_i,s(t)` | A, B | Probability that one cell of state `s` leaves box `i` during `[t, t + dt]` | Always bounded in `[0, 1)`; approaches `R_mig_i,s * dt` for small `dt` |
| `p_mig_ij,s(t)` | A, B | Conditional probability that a leaving cell picks specifically neighbor `j` | Always sums to `1` over `j in Nbr_i(t)`; weights steeper pressure drops and better chemotaxis higher |
| `F_mig_out_i,s` | B | Exact integer count of state `s` cells leaving box `i` during `[t, t + dt]` | Strictly bounded by `0 <= F_mig_out_i,s <= N_i,s_local` so box `i` never goes negative; `0` means no cells exit |
| `F_mig_i_to_j,s` | B | Exact integer count of state `s` cells crossing shared face from box `i` into neighbor `j` | Always sums identically to `F_mig_out_i,s` over `j in Nbr_i(t)`, conserving total cell count across the entire 3D grid |

---

#### Equation 12.5: Post-Migration Cell Count and Volume-Conserving Cell Size Update (`N_i,s`, `cellSize_i,s_final`)

```text
N_i,s_stay(t + dt) = N_i,s_local(t + dt) - F_mig_out_i,s(t)
N_i,s(t + dt)      = N_i,s_stay(t + dt) + Sum over j in Nbr_i(t) of F_mig_j_to_i,s(t)

If N_i,s(t + dt) > 0:
  cellSize_i,s_final(t + dt) = [ N_i,s_stay(t + dt) * cellSize_i,s(t + dt)
                                 + Sum over j in Nbr_i(t) of ( F_mig_j_to_i,s(t) * cellSize_j,s(t + dt) ) ]
                               / N_i,s(t + dt)
Else:
  cellSize_i,s_final(t + dt) = cellSize_i,s(t + dt)
```

**Core idea:** When cells migrate from neighbor `j` into box `i`, they physically carry their own individual cell volume `cellSize_j,s` with them, so box `i`'s updated average cell size must be a count-weighted mix of staying cells and incoming immigrants.

**Why it is shaped this way:**
- **Exact conservation of total cellular volume across faces:** Because local drug and osmotic concentrations vary from box to box (Eq. 11.2), cells of the same state `s` can be swollen in box `j` (`cellSize_j,s` large) and normal-sized in box `i` (`cellSize_i,s` smaller). If we simply multiplied the new count `N_i,s(t + dt)` by box `i`'s old `cellSize_i,s`, crossing a face would silently create or destroy physical volume without transferring water.
- **Exact telescoping sum:** Multiplying `cellSize_i,s_final` by `N_i,s(t + dt)` gives `N_i,s_stay * cellSize_i,s + Sum_j (F_mig_j_to_i,s * cellSize_j,s)`. Summing across all boxes `i` cancels every migrating cell's outgoing volume against its incoming volume identically - total `Sum_i VolCell_i` before and after migration is conserved to machine precision.
- **`Else` branch for empty states (`N_i,s(t + dt) = 0`):** Prevents `0 / 0` when all cells of state `s` leave a box, keeping a valid positive reference `cellSize_i,s` ready in case state `s` re-enters later.

**Extreme-case checks:**
- *When no cells enter from neighbors (`F_mig_j_to_i,s = 0` for all `j`):* `N_i,s = N_i,s_stay`, so `cellSize_i,s_final = cellSize_i,s` unchanged.
- *When cancer cells invade a previously empty healthy margin box (`N_i,s_stay = 0`, all `N_i,s` came from tumor rim box `j`):* The margin box automatically inherits the exact incoming volume `cellSize_j,s` of the invading cells, which then gradually adapts to the margin box's chemistry in the next step via Eq. 11.2.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `N_i,s_stay(t + dt)` | Cells of state `s` that remained inside box `i` during migration | Anchors `cellSize_i,s_final` toward box `i`'s pre-migration cell size |
| `F_mig_j_to_i,s(t)` | Incoming cells of state `s` arriving across face from neighbor `j` | Pulls `cellSize_i,s_final` toward neighbor `j`'s cell volume `cellSize_j,s` in exact proportion to immigrant share |
| `cellSize_i,s_final(t + dt)` | Post-migration volume-conserving average cell size of state `s` in box `i` | Guarantees `Sum_i VolCell_i` is strictly unchanged by spatial cell transport |

---

### Intuition for Step 13: Interstitial Fluid Pressure, Fluid Exchange, and Flux Limiter

*[<- Back to Step 13 Equations](#step-13-interstitial-fluid-pressure-fluid-exchange-and-flux-limiter)*

---

#### Equation 13.1: Local Interstitial Fluid Pressure (`P_fluid_i`)

```text
P_fluid_i(t) = P_0 + K_fluid * ( ( V_phys_i(t) / V_geom_i ) - 1 )
```

**Core idea:** On a fixed 3D Eulerian box that cannot stretch or shrink, stuffing more total physical volume (`V_phys_i`) into the box than its geometric size (`V_geom_i`) raises interstitial fluid pressure linearly above baseline `P_0`; clearing tissue out drops fluid pressure below `P_0`, creating gentle suction that pulls water back in so empty vacuum pockets never form.

**Why it is shaped this way:**
- **Dimensionless volume mismatch `(V_phys_i / V_geom_i) - 1`:** Using the ratio `V_phys_i / V_geom_i` makes fluid pressure completely **octree scale-invariant** - splitting 1 box into 8 divides both `V_phys_i` and `V_geom_i` by 8, leaving `P_fluid_i` unchanged. Subtracting `1` centers the mismatch at `0` when the box is exactly full (`V_phys_i = V_geom_i`).
- **Why total `V_phys_i` (unlike `P_solid_i` in Step 12):** Solid pressure `P_solid_i` tracks only solid-on-solid squeezing (`phi_solid_i`) and is clamped at `0`. Interstitial fluid pressure `P_fluid_i` responds to the **entire** tissue volume inside the box (cells + ECM + debris + fluid + other) and is deliberately allowed to dip *below* `P_0` when `V_phys_i < V_geom_i` - that pressure drop below `P_0` is what draws fluid in from blood vessels and neighbors after tumor cells die and clear out.
- **Linear bulk stiffness `K_fluid`:** Tissue fluid is nearly incompressible, so even a small fractional overfill (`V_phys_i / V_geom_i > 1`) multiplied by a stiff `K_fluid` produces a strong pressure spike that rapidly vents excess water across capillaries, lymphatics, and neighbor faces.

**Extreme-case checks:**
- *When `V_phys_i = V_geom_i` (normal balanced tissue):* `P_fluid_i = P_0` (baseline homeostatic interstitial pressure).
- *When `V_phys_i > V_geom_i` (growing tumor, immune infiltration, or needle fluid injection):* `P_fluid_i > P_0`, driving water outward and raising the CAR-T vascular entry barrier (`f_bar_i` in Step 19c).
- *When `V_phys_i < V_geom_i` (rapid debris clearance after chemo/ablation):* `P_fluid_i < P_0`, creating a local pressure sink that pulls fluid inward from capillaries and surrounding tissue until `V_phys_i` returns near `V_geom_i`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `V_phys_i(t) / V_geom_i` | Fractional physical fill ratio of fixed box `i` | `> 1` means overstuffed (high pressure pushing water out); `< 1` means underfilled (low pressure drawing water in) |
| `P_0` | Baseline homeostatic interstitial fluid pressure when `V_phys_i = V_geom_i` | Sets the neutral reference pressure (also the zero-barrier baseline for CAR-T entry in Step 19c) |
| `K_fluid` | Effective bulk fluid stiffness (incompressibility penalty) | Higher `K_fluid` enforces `V_phys_i ~ V_geom_i` more tightly and drives faster water venting (tightening Eq. 13.4's CFL bound) |
| `P_fluid_i(t)` | Local interstitial fluid pressure inside box `i` | Drives capillary filtration, lymphatic drainage, Darcy flow (Eq. 13.2), and convective drug washout (Step 9) |

---

#### Equation 13.2: Raw Physical Fluid Fluxes - Starling, Lymphatic, and Darcy Laws (`Q_vasc_i`, `Q_lymph_i`, `Q_raw_i_to_j`)

**Master equations:**

```text
Q_vasc_i(t)    = L_vasc_i * V_geom_i * ( P_cap_eff - P_fluid_i(t) )
Q_lymph_i(t)   = L_lymph_i * V_geom_i * max( 0, P_fluid_i(t) - P_lymph )

kappa_fl_i(t)  = kappa_fl_0 * exp( -c_perm * phi_solid_i(t) )
kappa_fl_ij(t) = ( 2 * kappa_fl_i(t) * kappa_fl_j(t) ) / ( kappa_fl_i(t) + kappa_fl_j(t) )

Q_raw_i_to_j   = kappa_fl_ij(t) * ( Area_ij / d_ij ) * max( 0, P_fluid_i(t) - P_fluid_j(t) )   for j in Nbr_i(t)
```

**High-level structure:** Implement the classical **Baxter–Jain** continuum physics of tumor fluid transport on a 3D adaptive grid: water leaks in or out across capillary walls (Part A), drains out through one-way lymphatic valves (Part B), and percolates through porous tissue spaces from high-pressure to low-pressure neighbor boxes (Part C).

##### Part A - Transvascular Capillary Filtration (Starling's Law, `Q_vasc_i`)

```text
Q_vasc_i(t) = L_vasc_i * V_geom_i * ( P_cap_eff - P_fluid_i(t) )
```

- **Why this term exists:** Blood capillaries are leaky pipes - fluid filters out of vessels into tissue when blood pressure exceeds tissue pressure, and reabsorbs back into vessels if tissue pressure ever climbs higher than `P_cap_eff`.
- **Why this math form:**
  - *`L_vasc_i * V_geom_i`:* Vascular wall surface area inside a box scales with box volume `V_geom_i`. Parameterizing `L_vasc_i` per unit volume keeps vascular leakage strictly **octree invariant** under 1-to-8 splits and 8-to-1 merges.
  - *Signed driving force `P_cap_eff - P_fluid_i(t)`:* Unlike lymphatics, capillaries allow two-way exchange (`P_cap_eff` already lumps hydrostatic capillary pressure minus osmotic oncotic pull). When tumor fluid pressure rises up to `P_cap_eff`, vascular inflow stalls automatically.
- **Edge case:** In avascular necrotic or ablated cores (`L_vasc_i = 0`), capillary fluid exchange shuts off completely (`Q_vasc_i = 0`).

##### Part B - One-Way Lymphatic Drainage (`Q_lymph_i`)

```text
Q_lymph_i(t) = L_lymph_i * V_geom_i * max( 0, P_fluid_i(t) - P_lymph )
```

- **Why this term exists:** In healthy tissue, lymphatic capillaries act as overflow drains that prevent fluid buildup and keep `P_fluid` low. Inside solid tumor cores, growing cancer cells crush lymphatic vessels (`L_lymph_i ~ 0`), trapping fluid inside the mass.
- **Why this math form:** Wrapping `P_fluid_i - P_lymph` inside `max(0, ...)` enforces **physical one-way lymphatic valves** - lymphatics can drain excess fluid out when `P_fluid_i > P_lymph`, but they never pump lymph backward into tissue when `P_fluid_i < P_lymph`. Scaling by `V_geom_i` preserves exact octree invariance.
- **Edge case:** Inside a tumor core where lymphatics are absent (`L_lymph_i = 0`), `Q_lymph_i = 0`; in surrounding healthy margin boxes (`L_lymph_i > 0`), lymphatics actively drain the fluid pushed out from the tumor rim.

##### Part C - Packing-Dependent Permeability and Harmonic-Mean Darcy Flow (`kappa_fl_i`, `kappa_fl_ij`, `Q_raw_i_to_j`)

```text
kappa_fl_i(t)  = kappa_fl_0 * exp( -c_perm * phi_solid_i(t) )
kappa_fl_ij(t) = ( 2 * kappa_fl_i(t) * kappa_fl_j(t) ) / ( kappa_fl_i(t) + kappa_fl_j(t) )
Q_raw_i_to_j   = kappa_fl_ij(t) * ( Area_ij / d_ij ) * max( 0, P_fluid_i(t) - P_fluid_j(t) )
```

- **Why this term exists:** Interstitial water flows through the microscopic porous gaps between cells and collagen fibers from higher-pressure boxes into lower-pressure neighbors (Darcy's law).
- **Why this math form:**
  - *`kappa_fl_0 * exp(-c_perm * phi_solid_i)`:* Tightly packed cells and dense ECM squeeze the pores shut, dropping hydraulic permeability exponentially while staying strictly positive (`> 0`).
  - *Harmonic mean `kappa_fl_ij`:* Water crossing face `(i, j)` travels through half of box `i` and half of box `j` in series - just like diffusivity in Eq. 9.1, resistances in series combine via the harmonic mean, which guarantees exact face symmetry (`kappa_fl_ij = kappa_fl_ji`) and ensures a dense impermeable wall (`kappa_fl_j -> 0`) actually blocks flow (`kappa_fl_ij -> 0`).
  - *Directed outflow `max(0, P_fluid_i - P_fluid_j)`:* Splits bidirectional Darcy flow cleanly into one-way non-negative outflows (`Q_raw_i_to_j >= 0` leaving `i`, and `Q_raw_j_to_i >= 0` entering `i` from `j`) so Equation 13.3's outflow limiter and Eq. 9.2's upwind drug convection plug in directly.
- **Edge case:** When two neighbors sit at equal fluid pressure (`P_fluid_i = P_fluid_j`), `Q_raw_i_to_j = Q_raw_j_to_i = 0`.

**How the parts interact:** Parts A, B, and C reproduce the famous **Baxter–Jain tumor pressure profile** automatically: inside the tumor, leaky capillaries (`L_vasc_i > 0`) push water in while crushed lymphatics (`L_lymph_i ~ 0`) fail to drain it, so `P_fluid_i` climbs to a high flat plateau near `P_cap_eff`. At the tumor rim bordering healthy margin boxes (which have working lymphatics and low `P_fluid`), `P_fluid` drops steeply - driving strong outward Darcy flow (`Q_raw_i_to_j`) that flushes drugs outward (Eq. 9.2) and pushes CAR-T cells away (Step 19c).

**Symbol Intuition Table (Shared Across Equation 13.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `L_vasc_i` | A | Capillary hydraulic conductance (leakiness) per unit box volume | Higher values speed fluid exchange with blood; `0` means avascular (no capillary filtration or reabsorption) |
| `P_cap_eff` | A | Effective capillary driving pressure (hydrostatic minus oncotic) | Sets the pressure ceiling that tumor IFP climbs toward; higher values drive stronger inflow into tissue |
| `L_lymph_i` | B | Lymphatic drainage conductance per unit box volume | Positive in healthy margin (drains excess fluid and keeps `P_fluid` low); `0` inside tumor core traps fluid and elevates IFP |
| `P_lymph` | B | One-way lymphatic valve pressure threshold | Drainage only activates when `P_fluid_i > P_lymph`; higher `P_lymph` delays lymphatic outflow |
| `kappa_fl_0` | C | Baseline tissue hydraulic permeability at zero solid packing | Higher values let fluid vent faster across neighbor faces; `0` shuts off inter-box Darcy flow |
| `c_perm` | C | Sensitivity of hydraulic permeability to solid packing fraction `phi_solid_i` | Higher values choke off fluid flow more sharply inside densely packed cores; `0` keeps permeability fixed at `kappa_fl_0` |
| `kappa_fl_ij(t)` | C | Symmetric harmonic-mean hydraulic permeability across shared face `(i, j)` | Dominated by whichever side of the face is denser/less permeable; guarantees flux symmetry |
| `Area_ij` | C | Shared face area between neighboring boxes `i` and `j` | Larger contact area increases Darcy fluid volume flow proportionally across the face |
| `d_ij` | C | Center-to-center distance between neighboring boxes `i` and `j` | Smaller `d_ij` steepens the pressure gradient `(P_fluid_i - P_fluid_j) / d_ij`, speeding up fluid flow |

---

#### Equation 13.3: Conservative Symmetric Outflow Limiter and Net Fluid Exchange (`beta_fl_i`, `netFluidEx_i`)

**Master equations:**

```text
Non-negative flux split & total raw outflow:
  Q_vasc_in_i   = max( 0,  Q_vasc_i(t) )
  Q_vasc_out_i  = max( 0, -Q_vasc_i(t) )
  Q_out_raw_i   = Q_vasc_out_i + Q_lymph_i(t) + Sum over j in Nbr_i(t) of Q_raw_i_to_j

Per-box outflow scaling factor beta_fl_i in [0, 1]:
  V_drain_max_i = max( 0, VolFluid_i(t) - VolFluid_min_i )
  beta_fl_i     = V_drain_max_i / ( Q_out_raw_i * dt )   if Q_out_raw_i * dt > V_drain_max_i
                = 1                                      otherwise

Symmetric limited fluxes and final net fluid exchange:
  Q_fl_i_to_j     = beta_fl_i * Q_raw_i_to_j       (used as outflow for i AND exact inflow for j)
  Q_vasc_eff_i    = Q_vasc_in_i - beta_fl_i * Q_vasc_out_i
  Q_lymph_eff_i   = beta_fl_i * Q_lymph_i(t)

  netFluidEx_i(t) = Q_vasc_eff_i - Q_lymph_eff_i
                  + Sum over j in Nbr_i(t) of ( Q_fl_j_to_i - Q_fl_i_to_j )
                  + Q_inj_i(t)
```

**High-level structure:** First check if box `i`'s combined raw outflows over step `dt` would drain more free water than actually exists above `VolFluid_min_i` (Part A); if so, scale down *every outgoing flux from box `i`* proportionally by `beta_fl_i` **before** handing those exact fluxes to neighbors as inflows, then add external injection water (Part B).

##### Part A - Non-Negative Outflow Budget and Scaling Factor (`Q_out_raw_i`, `V_drain_max_i`, `beta_fl_i`)

```text
Q_vasc_in_i   = max( 0,  Q_vasc_i(t) )
Q_vasc_out_i  = max( 0, -Q_vasc_i(t) )
Q_out_raw_i   = Q_vasc_out_i + Q_lymph_i(t) + Sum over j in Nbr_i(t) of Q_raw_i_to_j

V_drain_max_i = max( 0, VolFluid_i(t) - VolFluid_min_i )
beta_fl_i     = V_drain_max_i / ( Q_out_raw_i * dt )   if Q_out_raw_i * dt > V_drain_max_i   else 1
```

- **Why this term exists:** Because `P_fluid_i` depends on *total* volume `V_phys_i` (including dense cells and ECM), a heavily packed box can still have very high `P_fluid_i` even when its free interstitial water `VolFluid_i` is already down near `VolFluid_min_i`. Without an outflow limiter, high `P_fluid_i` would keep pushing water out and drive `VolFluid_i` below `VolFluid_min_i` (or even negative), even when Eq. 11.4 caps cell swelling at zero.
- **Why this math form:** Separating raw fluxes into strictly non-negative inflows and outflows isolates the exact worst-case water volume trying to leave box `i` during `[t, t + dt]` (`Q_out_raw_i * dt`). Dividing the safe drainable budget `V_drain_max_i` by `Q_out_raw_i * dt` produces a dimensionless throttle `beta_fl_i in [0, 1]` that trims all outgoing channels proportionally - and because the branch only runs when `Q_out_raw_i * dt > V_drain_max_i >= 0`, `Q_out_raw_i * dt > 0` strictly (zero division-by-zero risk).
- **Edge case:** In normal hydrated boxes where `VolFluid_i` has plenty of water above `VolFluid_min_i`, `beta_fl_i = 1` and the limiter stays completely inactive.

##### Part B - Symmetric Inter-Grid Conservation and External Injection Inflow (`Q_fl_i_to_j`, `netFluidEx_i`)

```text
Q_fl_i_to_j     = beta_fl_i * Q_raw_i_to_j
Q_vasc_eff_i    = Q_vasc_in_i - beta_fl_i * Q_vasc_out_i
Q_lymph_eff_i   = beta_fl_i * Q_lymph_i(t)

netFluidEx_i(t) = Q_vasc_eff_i - Q_lymph_eff_i
                + Sum over j in Nbr_i(t) of ( Q_fl_j_to_i - Q_fl_i_to_j )
                + Q_inj_i(t)
```

- **Why this term exists:** If you naively clamped `VolFluid_i(t + dt) = max(VolFluid_min_i, ...)` *after* updating fluid, neighbor `j` would still receive phantom water that box `i` never actually gave up - creating water out of thin air.
- **Why this math form:**
  - *Scale before summing inflows:* Defining `Q_fl_i_to_j = beta_fl_i * Q_raw_i_to_j` once per directed face and using that **exact same number** as box `i`'s outflow (`-Q_fl_i_to_j`) and neighbor `j`'s inflow (`+Q_fl_i_to_j`) guarantees that summing `(Q_fl_j_to_i - Q_fl_i_to_j)` across the whole 3D grid cancels identically to `0` (exact global water conservation).
  - *Inflows are never throttled:* `Q_vasc_in_i >= 0`, `Q_fl_j_to_i >= 0`, and external needle carrier fluid `Q_inj_i(t) >= 0` (from drug depots in Step 10 or CAR-T injections in Step 19) only *add* water to box `i`, so they can never push `VolFluid_i` below `VolFluid_min_i`.
- **Edge case:** Even in the worst case where every inflow is `0` (`Q_vasc_in_i = Q_fl_j_to_i = Q_inj_i = 0`) and `beta_fl_i < 1`, total water leaving box `i` equals `beta_fl_i * Q_out_raw_i * dt = V_drain_max_i` exactly, leaving `VolFluid_i(t) + netFluidEx_i(t) * dt = VolFluid_min_i` strictly.

**How the parts interact:** Parts A and B close the first half of the model's fluid positivity guarantee (`VolFluid_i(t) + netFluidEx_i(t) * dt >= VolFluid_min_i`), which hands a strictly non-negative water budget to Eq. 11.4's mitosis and swelling caps (`alpha_swell_i`) AND hands strictly non-negative, mass-conserving directed fluid streams (`Q_fl_i_to_j`, `Q_vasc_in_i`, `beta_fl_i * Q_vasc_out_i`, `Q_lymph_eff_i`) to Eq. 9.2's upwind convective solute transport.

**Symbol Intuition Table (Shared Across Equation 13.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Q_out_raw_i` | A | Sum of all raw outgoing water rates (vessels, lymphatics, Darcy faces) | If `Q_out_raw_i * dt > V_drain_max_i`, triggers `beta_fl_i < 1` to protect the hydration floor |
| `V_drain_max_i` | A | Free water currently available above `VolFluid_min_i` | Drops to `0` if box hits floor (`beta_fl_i = 0`, halting all fluid drainage until inflows refill box) |
| `beta_fl_i` | A, B | Symmetric outflow throttling factor in `[0, 1]` | `1` = unconstrained physical flow; `< 1` scales down all outgoing channels equally while keeping face flux conserved |
| `Q_fl_i_to_j` | B | Final conservative directed Darcy water flow from box `i` to neighbor `j` | Used identically as outflow for `i`, inflow for `j`, and convective solute carrier in Eq. 9.2 |
| `Q_inj_i(t)` | B | External needle carrier liquid volume rate (Step 10 drug or Step 19 CAR-T) | Adds water directly into box `i`, raising `P_fluid_i` on the next step to drive outward convective spread; `0` without local injection |
| `netFluidEx_i(t)` | B | Final conservative net interstitial fluid rate entering box `i` | Feeds directly into Eq. 11.4's `VolFluid_i(t + dt)` update |

---

#### Equation 13.4: Explicit Octree CFL Stability Bound (`dt_sub`)

```text
dt_sub << ( d_min^2 ) / max( K_fluid * kappa_fl_max, K_solid * mu_adv_max )
```

**Core idea:** Both Darcy fluid flow and solid-pressure cell pushing behave mathematically like pressure-diffusion equations whose explicit time-step limit shrinks with the **square** of the smallest octree box width (`d_min^2`), so deeply refined boxes require either a smaller global `dt` or faster internal sub-steps (`dt_sub = dt / n_sub`) to avoid pressure oscillations.

**Why it is shaped this way:**
- **Why `d_min^2` in the numerator:** In both Eq. 12.3 (`r_push_ij,s`) and Eq. 13.2 (`Q_raw_i_to_j / V_geom_i`), flux per unit volume scales with `Area_ij / (V_geom_i * d_ij) = d_ij^2 / (d_ij^3 * d_ij) = 1 / d_ij^2`. Every time an octree box splits 1-to-8 in Step 14, its side length `d_ij` cuts in half, which increases explicit flux stiffness by **4x** (`(1/2)^2 = 1/4`). The finest active box (`d_min`, bounded below by `V_min_box^(1/3)`) is always the strictest bottleneck.
- **Why `max(K_fluid * kappa_fl_max, K_solid * mu_adv_max)` in the denominator:** Check the physical units: `K_fluid` (`pressure`) times `kappa_fl_max` (`length^2 / (pressure * time)`) equals `length^2 / time` - an **effective fluid pressure-diffusion coefficient**! Likewise, `K_solid * mu_adv_max` is the **effective solid pressure-diffusion coefficient** (`length^2 / time`). Dividing `d_min^2` by the larger of the two gives the exact characteristic time (`time`) for a pressure wave to cross the smallest box.
- **Why sub-stepping (`dt_sub = dt / n_sub`) is offered:** Local biological events (cell division, drug decay, immune exhaustion) evolve over hours, whereas fluid pressure across tiny split boxes can stiffen to minutes. Running `n_sub` cheap mechanical/fluid sub-steps inside each outer Markov step keeps the simulation numerically stable without forcing you to run expensive Markov/PK updates every few seconds.

**Extreme-case checks:**
- *If `dt_sub` violates this bound:* Multiple high-pressure neighbors simultaneously dump more fluid or cells into a low-pressure box than it needs to equalize, causing it to overshoot past its neighbors and bounce back and forth (checkerboard pressure instability).
- *When `V_min_box` is lowered by 8x (one extra octree refinement level):* `d_min` halves, so `dt_sub` must be cut by **4x** (`n_sub` multiplied by `4`) to preserve the same stability margin.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `d_min` | Side length of the smallest active octree box (`>= V_min_box^(1/3)`) | Halving `d_min` shrinks the maximum stable explicit step `dt_sub` by `4x` |
| `K_fluid * kappa_fl_max` | Effective fluid pressure-diffusion coefficient (`length^2 / time`) | Stiffer fluid (`K_fluid`) or more permeable tissue (`kappa_fl_max`) speeds fluid equilibration and requires smaller `dt_sub` |
| `K_solid * mu_adv_max` | Effective solid pressure-diffusion coefficient (`length^2 / time`) | Stiffer solid tissue (`K_solid`) or faster cell advection (`mu_adv_max`) speeds solid pushing and requires smaller `dt_sub` |
| `dt_sub` | Mechanical/fluid sub-step size (`dt / n_sub`) | Smaller `dt_sub` prevents checkerboard pressure oscillations on finely split octree grids; violating the CFL bound causes instability |
| `n_sub` | Number of mechanical/fluid sub-steps per outer step `dt` | Larger `n_sub` shrinks `dt_sub` to maintain stability across refined octree levels at higher compute cost |

---

### Intuition for Step 14: Adaptive 3D Grid (Octree Split and Merge)

*[<- Back to Step 14 Equations](#step-14-adaptive-3d-grid-octree-split-and-merge)*

---

#### Equation 14.1: Scale-Invariant Composite Grid Dissimilarity (`Dissim_ij` and `Het_i`)

**Master equations:**

```text
1) Cell-state composition distance (Total Variation):
   p_i,s(t)     = N_i,s(t) / N_tot_i(t)
   d_comp_ij(t) = 0.5 * Sum over s in Set_live of | p_i,s(t) - p_j,s(t) |    if N_tot_i > 0 and N_tot_j > 0
                = 0                                                           if N_tot_i = 0 and N_tot_j = 0
                = 1                                                           if exactly one of N_tot_i, N_tot_j is 0

2) Physical volume-fraction / packing distance:
   d_dens_ij(t) = min( 1, 0.5 * ( |phi_cell_i - phi_cell_j| + |phi_ecm_i - phi_ecm_j|
                                  + |phi_dead_i - phi_dead_j| + |phi_fluid_i - phi_fluid_j| ) )

3) Microenvironment / substance distance:
   d_conc_ij(t) = max over q in Set_sub of [ omega_ref_q * | h_q(t, i) - h_q(t, j) | ]

Combined pairwise dissimilarity & local heterogeneity score:
   Dissim_ij(t) = w_comp * d_comp_ij(t) + w_dens * d_dens_ij(t) + w_conc * d_conc_ij(t)
   Het_i(t)     = max over j in Nbr_i(t) of Dissim_ij(t)
```

**High-level structure:** Measure how sharply tissue changes across any shared face `(i, j)` along three independent axes - who is living there (Part A), how tightly packed the physical tissue phases are (Part B), and how steeply drugs/oxygen/signals change (Part C) - then blend them into a single `[0, 1]` score that never depends on box size (Part D).

##### Part A - Cell-State Composition Distance (`d_comp_ij`, Total Variation)

```text
p_i,s(t)     = N_i,s(t) / N_tot_i(t)
d_comp_ij(t) = 0.5 * Sum over s in Set_live of | p_i,s(t) - p_j,s(t) |    (with 0/1 empty-box guards)
```

- **Why this term exists:** Two neighboring boxes might have the exact same total cell density yet completely different biology (for example, a sensitive clone bordering a resistant clone, or tumor cells bordering healthy stroma). Comparing state fractions detects clonal and tumor-rim boundaries.
- **Why this math form:**
  - *Normalized proportions `p_i,s`:* Comparing fractions instead of raw counts `N_i,s` ensures a big coarse box does not look "different" from a small split box purely because the big box holds 8 times more cells.
  - *Factor of `0.5`:* Because `p_i` and `p_j` each sum to `1`, the maximum possible L1 sum is `2` (zero overlap between states). Multiplying by `0.5` maps Total Variation distance cleanly into `[0, 1]`, where `d_comp_ij` literally equals the fraction of the population that differs between boxes `i` and `j`.
  - *Explicit empty-box cases:* Prevents `0 / 0` when a necrotic core or fluid cavity has `N_tot = 0`; two empty boxes are identical (`0`), while a populated box next to a completely empty box is a maximal boundary (`1`).
- **Edge case:** If Box `i` has `100` cells (`50% A, 50% B`) and Box `j` has `10,000` cells (`50% A, 50% B`), `d_comp_ij = 0` - which is why Part B is needed alongside Part A.

##### Part B - Physical Volume-Fraction / Packing Distance (`d_dens_ij`)

```text
d_dens_ij(t) = min( 1, 0.5 * ( |phi_cell_i - phi_cell_j| + |phi_ecm_i - phi_ecm_j|
                               + |phi_dead_i - phi_dead_j| + |phi_fluid_i - phi_fluid_j| ) )
```

- **Why this term exists:** Composition alone (`d_comp_ij`) is blind to total cell packing, dense fibrotic ECM walls, necrotic core edges, and fluid pockets. Comparing volume fractions detects physical tissue interfaces.
- **Why this math form:** Dividing every physical phase volume by `V_geom_i` makes each `phi` dimensionless and scale-invariant across mixed octree box sizes. Because the four fractions normally sum close to `1`, multiplying their L1 difference by `0.5` puts `d_dens_ij` on the exact same `[0, 1]` scale as `d_comp_ij`, and `min(1, ...)` enforces a strict upper cap of `1` even if one box is temporarily overstuffed (`V_phys_i / V_geom_i > 1`).
- **Edge case:** A densely packed tumor box bordering a sparse necrotic or fluid-filled cavity yields a large `d_dens_ij`, triggering fine resolution right along the cavity edge.

##### Part C - Normalized Microenvironment Distance (`d_conc_ij`)

```text
d_conc_ij(t) = max over q in Set_sub of [ omega_ref_q * | h_q(t, i) - h_q(t, j) | ]
```

- **Why this term exists:** Even inside a uniform block of identical tumor cells, steep spatial cliffs in oxygen (the hypoxic boundary) or drug penetration (the treatment front) must be finely resolved so Step 7 hazards stay accurate.
- **Why this math form:**
  - *Using Hill responses `h_q` instead of raw `C_q`:* Different substances have totally different physical units and scales (nanomolar drugs vs. millimolar glucose), and concentration jumps far above saturation (`C_q >> EC50_q`) barely change cell behavior. Comparing `h_q in [0, 1]` cancels all units and focuses refinement specifically around `EC50_q`, where biological responses actually turn on or off.
  - *Using `max` over `q` instead of an average:* If 1 active drug has a razor-sharp penetration front while 10 other substances are flat, averaging across all substances would dilute the jump by 11x and miss the front. Taking `max` guarantees that a steep cliff in *any* important substance (`omega_ref_q > 0`) drives refinement.
- **Edge case:** Setting `omega_ref_q = 0` lets you ignore passive or unimportant substances when deciding where to spend grid resolution.

##### Part D - Weighted Blend and Local Heterogeneity Score (`Dissim_ij`, `Het_i`)

```text
Dissim_ij(t) = w_comp * d_comp_ij(t) + w_dens * d_dens_ij(t) + w_conc * d_conc_ij(t)
Het_i(t)     = max over j in Nbr_i(t) of Dissim_ij(t)
```

- **Why this term exists:** Condenses all three dissimilarity axes across all neighbor faces of box `i` into one scalar trigger (`Het_i`) for splitting and one pairwise score (`Dissim_ij`) for merging.
- **Why this math form:** Because `w_comp + w_dens + w_conc = 1` and each component sits in `[0, 1]`, `Dissim_ij` and `Het_i` are strictly bounded in `[0, 1]` regardless of how many cell states or drugs exist. Taking `max` over face neighbors `j in Nbr_i(t)` ensures a box sitting on a sharp front along *just one* of its 6 faces (like the tumor edge) still triggers refinement instead of being washed out by 5 uniform faces.
- **Edge case:** In completely uniform healthy tissue far from the tumor (`d_comp = d_dens = d_conc = 0`), `Het_i = 0`, keeping outer margin boxes coarse and cheap.

**How the parts interact:** Because every term in `Dissim_ij` compares box `i` to its *actual neighbors* `j` using intensive, dimensionless quantities, the metric avoids any circular attempt to invent sub-box heterogeneity out of a well-mixed box while giving one consistent `[0, 1]` ruler for both splitting (`Het_i > Het_split`) and merging (`Dissim_mm' < Dissim_merge`).

**Symbol Intuition Table (Shared Across Equation 14.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `d_comp_ij(t)` | A, D | Fraction of live cell-state mix that differs between neighbors `i` and `j` | High at clone borders and the tumor/stroma rim; `0` when state proportions match |
| `d_dens_ij(t)` | B, D | Difference in physical phase packing (cells, ECM, dead debris, fluid) | High at necrotic core borders, fibrotic walls, and cavity edges; `0` when packing matches |
| `d_conc_ij(t)` | C, D | Steepest weighted Hill-response jump across all active substances | High across hypoxic boundaries and drug/injection penetration fronts; `0` when concentrations are flat |
| `omega_ref_q` | C | Importance weight (`[0, 1]`) for refining on substance `q`'s front | `1` gives full refinement priority to `q`; `0` prevents `q` from triggering grid splits |
| `w_comp` | D | Weight on cell-state composition distance `d_comp_ij` inside `Dissim_ij` (`w_comp + w_dens + w_conc = 1`) | Raising `w_comp` prioritizes octree refinement along clone and tumor-rim borders; `0` ignores composition fronts |
| `w_dens` | D | Weight on physical volume-fraction distance `d_dens_ij` inside `Dissim_ij` (`w_comp + w_dens + w_conc = 1`) | Raising `w_dens` prioritizes octree refinement along necrotic cores, fibrotic ECM walls, and cavities; `0` ignores packing fronts |
| `w_conc` | D | Weight on microenvironment substance distance `d_conc_ij` inside `Dissim_ij` (`w_comp + w_dens + w_conc = 1`) | Raising `w_conc` prioritizes octree refinement along hypoxic boundaries and drug/injection cliffs; `0` ignores chemical fronts |
| `Dissim_ij(t)` | D | Pairwise composite dissimilarity across shared face `(i, j)` | Higher values mark sharper fronts between `i` and `j`; permits 8-to-1 merge when all adjacent sibling pairs satisfy `Dissim_mm' < Dissim_merge` (`0` = identical neighbors) |
| `Het_i(t)` | D | Local worst-face heterogeneity score around box `i` (`max` of `Dissim_ij` over `Nbr_i`) | Drives 1-to-8 octree split when `Het_i > Het_split`; `0` keeps uniform background boxes coarse |

---

#### Equation 14.2: Slope-Limited Sub-Grid Gradient Reconstruction and Exact Conservation Weights (`u_m`, `w_split_m`)

**Master equations:**

```text
1) Neighbor-based gradient & bounds:
   Estimate grad_u_i = (gx, gy, gz) from u_j - u_i = dot( grad_u_i, x_box_j - x_box_i ) over j in Nbr_i(t)
   u_min = min( u_i, min over j in Nbr_i of u_j )
   u_max = max( u_i, max over j in Nbr_i of u_j )

2) Monotone slope-limited child density / concentration values (m = 1..8):
   u_m = u_i + psi_lim_i * dot( grad_u_i, x_box_m - x_box_i )
   Choose largest psi_lim_i in [0, 1] such that:   max( u_floor, u_min ) <= u_m <= u_max   for all m = 1..8

3) Exact conservation weights:
   w_split_m(u) = u_m / ( 8 * u_i )     if u_i > 0
                = 1 / 8                 if u_i = 0
```

**High-level structure:** When splitting one well-mixed cube into 8 sub-cubes, reconstruct a smooth tilted ramp across the 8 children from the surrounding neighbors (Part A), clamp the slope so it can never overshoot into fake peaks or negative densities, and turn the 8 child values into exact mass-conserving split fractions (Part B).

##### Part A - Neighbor-Reconstructed Gradient and Monotone Slope Limiter (`grad_u_i`, `psi_lim_i`, `u_m`)

```text
u_m = u_i + psi_lim_i * dot( grad_u_i, x_box_m - x_box_i )     (m = 1..8)
max( u_floor, u_min ) <= u_m <= u_max
```

- **Why this term exists:** Because each box is internally well-mixed, all spatial detail *inside* box `i` is absent - you cannot look inside box `i` to know which corner has more tumor cells. Splitting uniformly (`1/8` each) works, but creates blocky flat staircases across steep drug or tumor fronts. Looking at face neighbors `Nbr_i(t)` provides a non-circular, physically grounded estimate of which way the field slopes across box `i`.
- **Why this math form:**
  - *Least-squares gradient fit:* Works seamlessly even when box `i` borders a mix of coarse and fine neighbors at irregular center offsets `x_box_j - x_box_i`.
  - *Slope limiter `psi_lim_i in [0, 1]`:* A raw linear extrapolation near a sharp cliff (like `u_i = 0.05` next to `u_j = 0.90`) can easily predict a negative child density (`u_m < 0`) or a fake new maximum (`u_m > u_max`). Shrinking the slope by the largest `psi_lim_i in [0, 1]` that keeps every child inside `[max(u_floor, u_min), u_max]` guarantees **monotonicity** (zero spurious peaks, zero negative densities).
  - *Physical floor `u_floor`:* Setting `u_floor = 0` protects non-negativity of cells, ECM, debris, and concentrations, while setting `u_floor = VolFluid_min_i / V_geom_i` guarantees every single child box strictly satisfies `VolFluid_m >= VolFluid_min_m = VolFluid_min_i / 8` immediately after splitting!
- **Edge case:** If box `i` is a strict local peak or valley (`u_i = u_max` or `u_i = u_min`), any non-zero slope would push at least one child outside `[u_min, u_max]`, so `psi_lim_i` automatically drops to `0` and the split safely falls back to flat `u_m = u_i` (`w_split_m = 1/8`).

##### Part B - Exact Conservation Weights from Cube Symmetry (`w_split_m(u)`)

```text
w_split_m(u) = u_m / ( 8 * u_i )     if u_i > 0
             = 1 / 8                 if u_i = 0
```

- **Why this term exists:** Splitting a box changes only the spatial resolution - it must NEVER create or destroy a single cell, drop of water, or molecule of drug.
- **Why this math form:** Because the 8 child centers `x_box_m` of a cuboidal box sit in exact opposite pairs around parent center `x_box_i`, their offset vectors cancel identically: `Sum_{m=1..8} (x_box_m - x_box_i) = (0, 0, 0)`. Summing `u_m` over `m = 1..8` therefore kills the gradient term completely, leaving `Sum_{m=1..8} u_m = 8 * u_i` **exactly** for *any* `grad_u_i` and *any* `psi_lim_i`! Dividing `u_m` by `8 * u_i` automatically yields non-negative weights that sum identically to `1` (`Sum_{m=1..8} w_split_m(u) = 1`), with the `u_i = 0` branch preventing `0 / 0`.
- **Edge case:** If a slope runs steeply left-to-right across box `i`, the 4 right-hand children get `w_split_m > 1/8` and the 4 left-hand children get `w_split_m < 1/8`, preserving the continuous front smoothly while conserving `100%` of the parent's total amount.

**How the parts interact:** Part A uses neighbor geometry to preserve smooth gradients across octree refinement without ever violating positivity or the fluid floor, and Part B exploits 3D octree symmetry so exact conservation holds algebraically without needing any ad-hoc renormalization patch.

**Symbol Intuition Table (Shared Across Equation 14.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `grad_u_i` | A | Estimated 3D slope of density or concentration field `u` across box `i` | Steeper slope tilts more mass toward the high-side children; `(0, 0, 0)` gives uniform `1/8` split |
| `u_min` | A | Local neighborhood lower bound across box `i` and `Nbr_i` | Sets the lower edge of the monotone window, preventing fake new valleys on split |
| `u_max` | A | Local neighborhood upper bound across box `i` and `Nbr_i` | Sets the upper edge of the monotone window, preventing fake new peaks on split |
| `u_floor` | A | Hard physical minimum density (`0` normally; `VolFluid_min_i / V_geom_i` for fluid) | Guarantees every child box starts strictly above its physical non-negativity / fluid floor |
| `psi_lim_i` | A | Monotone slope limiter scaling `grad_u_i` inside `[0, 1]` | `1` keeps full linear ramp; `0` flattens to uniform `1/8` split at local peaks/valleys |
| `w_split_m(u)` | B | Exact fraction of parent box `i`'s total quantity assigned to child `m` | Always `>= 0` and sums identically to `1` over `m = 1..8` |

---

#### Equation 14.3: 1-to-8 Octree Splitting Triggers and Conservative State Transfer

**Master equations:**

```text
Split trigger (both required):
  V_geom_i > V_min_box   AND   ( Het_i(t) > Het_split  OR  cancer enters coarse margin  OR  active depot i in Set_loc_q / R_CAR_inj > 0 )

Conservative transfer to children m = 1..8:
  V_geom_m = V_geom_i / 8,   VolFluid_min_m = VolFluid_min_i / 8,   AV_q(m) = AV_q(i) / 8
  w_inj_q,m = w_inj_q,i / 8,   w_CAR_m = w_CAR_i / 8   (keeping Sum_m w_inj_q,m = w_inj_q,i, Sum_m w_CAR_m = w_CAR_i)

  Integer cells & lagged deaths:
    ( N_1,s, ..., N_8,s )                 ~ Multinomial( N_i,s, ( w_split_1(N_s/V_geom), ..., w_split_8(N_s/V_geom) ) )
    ( TrueDeath_1,s, ..., TrueDeath_8,s ) ~ Multinomial( TrueDeath_i,s, ( w_split_1(TrueDeath/V_geom), ..., w_split_8(TrueDeath/V_geom) ) )
    cellSize_m,s = cellSize_i,s

  Continuous immune pools & volumes:
    X_m = w_split_m(X / V_geom) * X_i     for X in {Mac, E_A, E_X, E_CAR_A, E_CAR_X, ECMamt, VolFluid, VolDead, VolOther}

  PK substance amounts:
    If i in (Set_Nc \ Set_loc_q) and q in (Set_sub_dyn U Set_sub_homeo):   Amt_q(t, m) = C_q(t, c) * AV_q(m)
    Else:                                                                   Amt_q(t, m) = C_q_m * AV_q(m)
```

**High-level structure:** Split a coarse fixed cube into 8 equal sub-cubes strictly where high spatial accuracy matters (Part A), move discrete integer cell and death counts using Multinomial draws so counts stay exact integers (Part B), and split continuous immune pools, tissue volumes, and PK drug mass with zero leakage (Part C).

##### Part A - Refinement Triggers and Resolution Floor (`V_min_box`, `Het_split`)

```text
V_geom_i > V_min_box   AND   ( Het_i(t) > Het_split  OR  cancer enters coarse margin  OR  active depot )
```

- **Why this term exists:** On a fixed Eulerian grid, splitting is NOT caused by box swelling - it is a smart computational microscope that zooms in on steep biological fronts (`Het_i > Het_split`), newly invaded healthy margin boxes, and localized needle depots (`Set_loc_q`, `R_CAR_inj > 0`) while keeping uniform background tissue coarse.
- **Why this math form:** Enforcing `V_geom_i > V_min_box` sets a hard resolution floor for two vital reasons: (1) physically, boxes must stay large enough to hold macroscopic tissue mixtures and well-defined local concentrations; (2) numerically, Eq. 13.4's CFL timestep shrinks by 4x per refinement level, so `V_min_box` caps the worst-case timestep stiffness (`d_min >= V_min_box^(1/3)`). Optional **2:1 balance** prevents a coarse box from touching 16 tiny boxes on one face, keeping neighbor gradients clean.
- **Edge case:** Even if `Het_i = 1` across a razor-sharp surgical margin, once a box hits `V_geom_i <= V_min_box` it stops subdividing further.

##### Part B - Exact Integer Conservation for Cells and Lagged Deaths (Multinomial Split)

```text
( N_1,s, ..., N_8,s )                 ~ Multinomial( N_i,s, ( w_split_1(N_s/V_geom), ..., w_split_8(N_s/V_geom) ) )
( TrueDeath_1,s, ..., TrueDeath_8,s ) ~ Multinomial( TrueDeath_i,s, ( w_split_1(TrueDeath/V_geom), ..., w_split_8(TrueDeath/V_geom) ) )
cellSize_m,s = cellSize_i,s
```

- **Why this term exists:** Multiplying `w_split_m * N_i,s` deterministically produces non-integer numbers (like `1.37` resistant cells per child), which breaks Step 8's and Step 12's integer Multinomial/Binomial draws. Meanwhile, because Step 14 runs at the end of the step (Step 21 Step 5) and the *next* step's Step 1a reads `TrueDeath_i,s` for `Prod_lysis` and `Ag_tot`, failing to split `TrueDeath_i,s` would silently erase that step's death alarm signal when parent `i` becomes inactive.
- **Why this math form:** Sampling a single Multinomial draw with probabilities `(w_split_1, ..., w_split_8)` guarantees:
  1. Every child receives a non-negative integer count (`N_m,s >= 0`).
  2. Total cell count is conserved strictly (`Sum_{m=1..8} N_m,s = N_i,s`).
  3. Because every child inherits `cellSize_m,s = cellSize_i,s`, total live cellular volume is also conserved identically (`Sum_{m=1..8} VolCell_m = VolCell_i`).
- **Edge case:** If parent `i` holds a single lone resistant mutant (`N_i,s = 1`), the Multinomial draw places that whole cell into exactly one of the 8 children (biased toward the higher-weight side) instead of smearing `1/8` of a cell everywhere.

##### Part C - Exact Continuous Volume, Intensive Parameter, and PK Mass Conservation

```text
X_m = w_split_m(X / V_geom) * X_i     for continuous volumes & immune pools
If i in (Set_Nc \ Set_loc_q) and q in (Set_sub_dyn U Set_sub_homeo):   Amt_q(t, m) = C_q(t, c) * AV_q(m)
Else:                                                                   Amt_q(t, m) = C_q_m * AV_q(m)
```

- **Why this term exists:** Extensive quantities (volumes, dry ECM mass, immune counts, drug amounts, and needle depot weights `w_inj_q,i`, `w_CAR_i`) must sum across the 8 children back to the parent's exact value, while **intensive** tissue properties (`K_part_q`, `k_vasc_q`, `D_eff_q`, `L_vasc`, `L_lymph`, `s_Mac`, `k_auto`, `kappa_fl_0`, `phi_max`, `k_inf`, `k_eff`, `ECMspecVol`) describe local material density/conductance per unit volume and must stay unchanged when cut into 8 pieces.
- **Why this math form:**
  - *Separate `Set_Nc \ Set_loc_q` vs. `Else` branch for PK:* Inside the lumped well-perfused pool, every child inherits `C_q(t, c)` and `AV_q(m) = AV_q(i) / 8`, so `Sum_m Amt_q(t, m) = Amt_q(t, i)` and central totals `AV_q(c)`, `Amt_q(t, c)` remain untouched. Inside `Set_Np`, `Set_loc_q` (crucially avoiding the `Set_Nc` shortcut on active needle depots!), or Category 3 (`MMP`, `acid`, `lysis`), reconstructing `C_q_m` on `C_q` gives `Sum_m (C_q_m * AV_q(i) / 8) = C_q(t, i) * AV_q(i) = Amt_q(t, i)` identically.
  - *Dynamic `AV_q(m)` safeguard:* If the optional dynamic `AV_q` extension is active (making `AV_q(m)` unequal across children), dividing by `Sum_{m'} [C_q_m' * AV_q(m')]` restores exact mass conservation.
- **Edge case:** Splitting parent `i` leaves total tumor cell count, total immune count, total `V_phys`, and total drug mass `Amt_q` invariant to machine precision.

**How the parts interact:** Parts A, B, and C guarantee that adaptive mesh refinement is purely a **numerical precision upgrade** - the underlying physical quantities never jump, leak, or drift just because a cube was subdivided into 8 smaller cubes.

**Symbol Intuition Table (Shared Across Equation 14.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `V_min_box` | A | Minimum permitted octree box volume (resolution floor) | Smaller `V_min_box` gives sharper spatial detail at the cost of more boxes and a 4x smaller CFL step per level |
| `Het_split` | A | Heterogeneity threshold triggering a 1-to-8 split (`0 < Het_split < 1`) | Lower `Het_split` refines more aggressively across gentler gradients; higher values keep the grid coarser |
| `AV_q(m) = AV_q(i) / 8` | C | Child apparent PK distribution volume under piecewise-constant `K_part_q` | Sums identically to `AV_q(i)`, keeping `AV_q(c)` and total drug mass unchanged |
| `w_inj_q,m` | C | Child share of an active intratumoral drug depot weight | Summing `w_inj_q,m` over `m = 1..8` back to `w_inj_q,i` keeps total injected drug dose/rate conserved when a depot box splits |
| `w_CAR_m` | C | Child share of an active intratumoral CAR-T depot weight | Summing `w_CAR_m` over `m = 1..8` back to `w_CAR_i` keeps total injected CAR-T dose/rate conserved when a depot box splits |
| `TrueDeath_m,s(t, mode)` | B | Child share of the current step's lagged death count | Preserves next step's `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) seamlessly across a split |

---

#### Equation 14.4: 8-to-1 Octree Merging Gates and Conservative Coarsening (`m = 1..8 -> P`)

**Master equations:**

```text
All 5 merge gates must hold simultaneously for complete sibling group m = 1..8 sharing parent P:
  1) All 8 siblings are active leaf boxes AND V_geom_P = Sum_{m=1..8} V_geom_m <= V_max_box
  2) Perfusion lock: all 8 in Set_Nc, OR all 8 in Set_Np
  3) Injection lock: for every q, all 8 in Set_loc_q, OR none in Set_loc_q
  4) Hysteresis homogeneity: Dissim_mm'(t) < Dissim_merge   for every adjacent sibling pair (m, m')   (Dissim_merge < Het_split)
  5) 2:1 balance check (if enabled)

Conservative transfer from siblings m = 1..8 to parent P:
  Integer cells & volume-conserving cell sizes:
    N_P,s(t)        = Sum_{m=1..8} N_m,s(t)
    cellSize_P,s(t) = [ Sum_{m=1..8} ( N_m,s(t) * cellSize_m,s(t) ) ] / N_P,s(t)   if N_P,s(t) > 0
                    = ( 1 / 8 ) * Sum_{m=1..8} cellSize_m,s(t)                     if N_P,s(t) = 0
    TrueDeath_P,s   = Sum_{m=1..8} TrueDeath_m,s

  Continuous volumes, immune pools & ECM specific volume:
    X_P          = Sum_{m=1..8} X_m      for X in {Mac, E_A, E_X, E_CAR_A, E_CAR_X, ECMamt, VolECM, VolFluid, VolDead, VolOther, w_inj_q, w_CAR}
    ECMspecVol_P = VolECM_P / ECMamt_P   if ECMamt_P > 0   else (1 / 8) * Sum_{m=1..8} ECMspecVol_m

  PK mass-conserving concentration merge:
    AV_q(P)    = Sum_{m=1..8} AV_q(m)
    Amt_q(t,P) = Sum_{m=1..8} Amt_q(t, m)
    C_q(t, P)  = Amt_q(t, P) / AV_q(P) = [ Sum_{m=1..8} ( C_q(t, m) * AV_q(m) ) ] / [ Sum_{m=1..8} AV_q(m) ]
```

**High-level structure:** After splitting finishes, collapse flat 8-sibling groups back into one coarser parent cube `P` only when all five structural/hysteresis locks pass (Part A), while weighting merged cell sizes, ECM specific volumes, and drug concentrations so total physical volume and drug mass are conserved identically (Parts B and C).

##### Part A - The Five Merge Gates and Hysteresis (`Dissim_merge < Het_split`)

```text
Complete 8-sibling leaf group + V_geom_P <= V_max_box + same Set_Nc/Set_Np + same Set_loc_q + Dissim_mm' < Dissim_merge + 2:1 balance
```

- **Why this term exists:** As a tumor shrinks under therapy or a needle depot washes out, previously steep regions flatten out and no longer need fine boxes. Merging reclaims compute speed - but reckless merging would create jagged non-cuboidal shapes, blend incompatible PK regimes, or cause boxes to split and re-merge every single step.
- **Why this math form:**
  - *Complete 8-sibling octree group:* Guarantees every merged box `P` remains a clean fixed cuboid with trivial face areas `Area_ij` and center distances `d_ij`. (And running merges *after* splits fixes any temporary over-refinement without blocking newly needed splits.)
  - *Perfusion (`Set_Nc / Set_Np`) and injection (`Set_loc_q`) boundary locks:* Boxes in `Set_Nc \ Set_loc_q` obey the algebraic blood shortcut `C_q = C_q(t, c)`, while boxes in `Set_Np` or `Set_loc_q` obey differential equations. Never merging across those boundaries keeps the PK compartment partition mathematically clean.
  - *Hysteresis (`Dissim_merge < Het_split`, e.g., `0.5 * Het_split`):* Creates a deadband between splitting and merging. If `Dissim_merge` equaled `Het_split`, tiny random Multinomial cell fluctuations around the threshold would make boxes chatter (split -> merge -> split) endlessly.
- **Edge case:** Under Surgery Option A2 (Step 20a), deleting excised boxes breaks incomplete sibling groups touching the stitched seam, so those incomplete groups automatically fail Gate 1 and stay locked against merges.

##### Part B - Exact Volume-Conserving `cellSize_P,s` and `ECMspecVol_P`

```text
cellSize_P,s(t) = [ Sum_{m=1..8} ( N_m,s(t) * cellSize_m,s(t) ) ] / N_P,s(t)   (if N_P,s > 0)
ECMspecVol_P    = VolECM_P / ECMamt_P                                          (if ECMamt_P > 0)
```

- **Why this term exists:** Even when 8 sibling boxes are similar enough to merge, their individual cell sizes `cellSize_m,s` (or ECM hydration `ECMspecVol_m`) can differ slightly due to subtle local drug differences. Taking a naive unweighted average `(1/8) * Sum cellSize_m,s` would silently create or destroy physical cellular volume whenever cell counts `N_m,s` differ across the 8 siblings.
- **Why this math form:** Weighting `cellSize_m,s` by each sibling's exact count `N_m,s` (and defining `ECMspecVol_P = VolECM_P / ECMamt_P`) makes `N_P,s * cellSize_P,s = Sum_m (N_m,s * cellSize_m,s)` and `ECMamt_P * ECMspecVol_P = Sum_m VolECM_m` hold **identically**. Every extensive volume (`VolCell_P`, `VolECM_P`, `VolFluid_P`, `VolDead_P`, `VolOther_P`) therefore sums cleanly to `V_phys_P = Sum_m V_phys_m`, and `VolFluid_P >= Sum_m VolFluid_min_m = VolFluid_min_P` is preserved automatically.
- **Edge case:** When `N_P,s = 0` or `ECMamt_P = 0`, the explicit `Else` branch falls back to the simple sibling average `(1/8) * Sum`, avoiding `0 / 0` cleanly.

##### Part C - Apparent-Volume-Weighted PK Concentration Merge (`C_q(t, P)`)

```text
AV_q(P)    = Sum_{m=1..8} AV_q(m)
Amt_q(t,P) = Sum_{m=1..8} Amt_q(t, m)
C_q(t, P)  = Amt_q(t, P) / AV_q(P) = [ Sum_{m=1..8} ( C_q(t, m) * AV_q(m) ) ] / [ Sum_{m=1..8} AV_q(m) ]
```

- **Why this term exists:** Weighting merged concentration by total geometric volume `V_geom_m` fails whenever siblings have slightly different partition coefficients `K_part_q(m)` (or different dynamic `AV_q(m)`), silently creating or destroying drug molecules on merge.
- **Why this math form:** Summing substance mass `Amt_q(t, m)` and apparent distribution volume `AV_q(m)` first, then dividing `Amt_q(t, P) / AV_q(P)`, guarantees exact substance mass conservation on every merge. Effective partition coefficient `K_part_q(P) = AV_q(P) / V_geom_P` updates consistently.
- **Edge case:** If all 8 siblings lie in `Set_Nc \ Set_loc_q` for a blood-supplied substance (`C_q(t, m) = C_q(t, c)` for every `m`), then `C_q(t, P) = C_q(t, c)` identically and central blood totals `AV_q(c)`, `Amt_q(t, c)` do not change by a single bit.

**How the parts interact:** Merging is the exact conservative inverse of splitting - Gates 1–5 ensure coarsening only happens on safe, flat, PK-compatible cuboids without oscillatory chattering, while count-, mass-, and `AV_q`-weighted averages keep every physical conservation law unbroken.

**Symbol Intuition Table (Shared Across Equation 14.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `V_max_box` | A | Maximum permitted merged box volume (coarseness ceiling) | Larger `V_max_box` allows huge uniform healthy margins to merge aggressively for speed |
| `Dissim_merge` | A | Maximum sibling dissimilarity allowing an 8-to-1 merge (`< Het_split`) | Smaller gap to `Het_split` risks split-merge chatter; wider hysteresis (`~0.5 * Het_split`) stabilizes the mesh |
| `cellSize_P,s(t)` | B | Count-weighted merged average cell volume of state `s` in parent `P` | Guarantees `VolCell_P = Sum_m VolCell_m` identically on merge |
| `ECMspecVol_P` | B | Mass-weighted merged hydrated ECM specific volume in parent `P` | Guarantees `VolECM_P = Sum_m VolECM_m` identically on merge |
| `AV_q(P)` | C | Summed apparent PK distribution volume of merged parent box `P` (`Sum_m AV_q(m)`) | Sets parent box `P`'s total storage capacity and effective `K_part_q(P) = AV_q(P) / V_geom_P`; siblings with larger `AV_q(m)` carry more weight in `C_q(t, P)` |
| `C_q(t, P)` | C | `AV_q`-weighted merged concentration in parent box `P` (`Amt_q(t, P) / AV_q(P)`) | Guarantees total drug mass `Amt_q(t, P) = Sum_m Amt_q(t, m)` is strictly conserved on merge; stays equal to `C_q(t, c)` if all 8 siblings lie in `Set_Nc \ Set_loc_q` |

---

### Intuition for Step 15: Systemic Organ Toxicity and Clearance Feedback

*[<- Back to Step 15 Equations](#step-15-systemic-organ-toxicity-and-clearance-feedback)*

---

#### Equation 15.1: Generalized Friberg Stem-Cell Transit Model (Fast-Renewing Healthy Tissues)

**Master equations:**

```text
E_inhib_u(t) = min( 1, max( 0,
    Sum over q in Set_sub_dyn of [ Emax_in_u,q * h_u,q(C_q(t, comp_u)) ]
  + Sum over q < r in Set_sub_dyn of [ Emax_in_int_u,q,r * h_u,q(C_q(t, comp_u)) * h_u,r(C_r(t, comp_u)) ]
  + E_crs_u * h_CRS_eff(t) ) )

E_kill_u(t)  = max( 0,
    Sum over q in Set_sub_dyn of [ Emax_kl_u,q * h_u,q(C_q(t, comp_u)) ]
  + Sum over q < r in Set_sub_dyn of [ Emax_kl_int_u,q,r * h_u,q(C_q(t, comp_u)) * h_u,r(C_r(t, comp_u)) ] )

dStem_u / dt    = k_tr_u * Stem_u(t) * ( 1 - E_inhib_u(t) ) * ( W_u0 / max(W_u(t), eps_u) )^gamma_u
                - ( k_tr_u + E_kill_u(t) ) * Stem_u(t)

dTr_u,1 / dt    = k_tr_u * ( Stem_u(t) - Tr_u,1(t) )
dTr_u,idx / dt  = k_tr_u * ( Tr_u,(idx-1)(t) - Tr_u,idx(t) )     for idx = 2, 3, ..., m_tr_u
dW_u / dt       = k_tr_u * Tr_u,m_tr_u(t) - k_circ_u * W_u(t)

Healthy steady state & transit lag:
  Stem_u0 = Tr_u,1_0 = ... = Tr_u,m_tr_u_0 = ( k_circ_u / k_tr_u ) * W_u0
  MTT_u   = ( m_tr_u + 1 ) / k_tr_u
  Safety constraint:  W_u(t) >= W_u_crit     for all t in [0, T]
```

**High-level structure:** Chemotherapy and inflammatory storms hit fast-dividing stem cells (`Stem_u`, Part A), while mature functional cells (`W_u`) only drop days later after an empty wave travels down a multi-stage maturation conveyor belt (`Tr_u,1 -> ... -> Tr_u,m_tr_u`, Part C), triggering a homeostatic rebound signal `(W_u0 / W_u)^gamma_u` that speeds stem-cell recovery once blood counts fall (Part B).

##### Part A - Separated Cytostatic Inhibition (`E_inhib_u`) vs. Cytotoxic Kill (`E_kill_u`)

```text
E_inhib_u(t) = min( 1, max( 0, Sum Emax_in_u,q * h_u,q + Sum Emax_in_int_u,q,r * h_u,q * h_u,r + E_crs_u * h_CRS_eff(t) ) )
E_kill_u(t)  = max( 0, Sum Emax_kl_u,q * h_u,q + Sum Emax_kl_int_u,q,r * h_u,q * h_u,r )
```

- **Why this term exists:** Fast-renewing tissues like bone marrow and gut lining are harmed in two distinct ways: cytostatic drugs and severe CAR-T cytokine storms (`E_crs_u * h_CRS_eff`, capturing ICAHT hematotoxicity) freeze stem-cell division (`E_inhib_u`), while strongly cytotoxic drugs directly kill existing stem cells (`E_kill_u`).
- **Why this math form:**
  - *Why `E_inhib_u` is clamped strictly to `[0, 1]` (`min(1, max(0, ...))`):* Without the `max(0, ...)` floor, strong two-drug antagonism (`Emax_in_int < 0`) would make `1 - E_inhib_u > 1`, causing chemotherapy to *stimulate* stem-cell division. Without the `min(1, ...)` ceiling, strong drug combinations (`E_inhib_u > 1`) would flip `(1 - E_inhib_u)` negative inside `dStem_u / dt` - which would then get multiplied by the huge rebound factor `(W_u0 / W_u)^gamma_u` and artificially *amplify* stem-cell death when blood counts are low!
  - *Why `E_kill_u` sits outside the rebound term:* Placing direct cytotoxic killing inside `-(k_tr_u + E_kill_u) * Stem_u` ensures homeostatic rebound only amplifies *regrowth*, never drug-induced cell death.
- **Edge case:** Setting `E_kill_u = 0` and `E_crs_u = 0` recovers purely cytostatic suppression (the classic Friberg 2002 form); setting `E_crs_u = 0` for non-marrow tissues like `GI_mucosa` keeps CRS hematotoxicity confined to blood lineages.

##### Part B - Stem-Cell Self-Renewal and Homeostatic Rebound (`dStem_u / dt`)

```text
dStem_u / dt = k_tr_u * Stem_u(t) * ( 1 - E_inhib_u(t) ) * ( W_u0 / max(W_u(t), eps_u) )^gamma_u
             - ( k_tr_u + E_kill_u(t) ) * Stem_u(t)
```

- **Why this term exists:** In a healthy body, stem cells replace themselves at the exact rate they exit into maturation (`k_tr_u * Stem_u`). When blood counts `W_u` crash below healthy baseline `W_u0`, endogenous growth factors (like G-CSF for neutrophils or EPO for RBCs) surge and force surviving stem cells to divide much faster than normal to rebuild the tissue.
- **Why this math form:**
  - *Feedback ratio `(W_u0 / max(W_u, eps_u))^gamma_u`:* At healthy baseline (`W_u = W_u0`), the ratio equals `1`, so production balances exit (`dStem_u / dt = 0`). When `W_u < W_u0`, the ratio rises above `1` (tuned by exponent `gamma_u`), creating both rapid recovery and the realistic slight **rebound overshoot** above `W_u0` seen clinically after chemo cycles.
  - *Zero floor `max(W_u, eps_u)`:* Prevents `W_u0 / 0` numerical blow-up if an extreme test dose drives `W_u -> 0` during schedule optimization.
- **Edge case:** When `E_inhib_u = 1` (complete mitotic arrest), proliferation drops cleanly to `0`, and `Stem_u` drains away at rate `-(k_tr_u + E_kill_u) * Stem_u` without ever turning negative.

##### Part C - Maturation Transit Pipeline, Lag Time, and Generalized Steady State (`Tr_u`, `W_u`, `MTT_u`)

```text
dTr_u,1 / dt    = k_tr_u * ( Stem_u(t) - Tr_u,1(t) )
dTr_u,idx / dt  = k_tr_u * ( Tr_u,(idx-1)(t) - Tr_u,idx(t) )     for idx = 2, ..., m_tr_u
dW_u / dt       = k_tr_u * Tr_u,m_tr_u(t) - k_circ_u * W_u(t)

Stem_u0 = Tr_u,1_0 = ... = Tr_u,m_tr_u_0 = ( k_circ_u / k_tr_u ) * W_u0
MTT_u   = ( m_tr_u + 1 ) / k_tr_u
```

- **Why this term exists:** After a chemotherapy dose, a patient's white blood cells do not crash on Day 1 - mature cells already in the pipeline keep entering the bloodstream for days, so counts bottom out (nadir) 7–14 days later for neutrophils (or 3–7 days for GI/oral mucosa). A single 1-compartment ODE cannot produce that delayed dip.
- **Why this math form:**
  - *Chain of `m_tr_u` transit boxes:* Mathematically creates an Erlang-distributed maturation delay with mean transit time `MTT_u = (m_tr_u + 1) / k_tr_u`, delaying the nadir realistically using just one rate parameter `k_tr_u`.
  - *Allowing `k_circ_u != k_tr_u`:* Classic Friberg (2002) sets `k_circ_u = k_tr_u` for short-lived neutrophils, which gives `Stem_u0 = W_u0`. Decoupling `k_circ_u` lets the exact same template model long-lived mature cells like RBCs (~120 days) or platelets (~7–10 days) alongside fast-shedding mucosa, with exact baseline steady state `(k_circ_u / k_tr_u) * W_u0` (setting every derivative to `0` yields `k_tr_u * Tr_u,m_tr_u_0 = k_circ_u * W_u0`).
- **Edge case:** Setting `u = neutrophils`, `m_tr_u = 3`, `k_tr_u = k_circ_u`, and `E_kill_u = 0` reproduces the exact 5-compartment clinical Friberg model.

**How the parts interact:** Because `W_u` lags behind `Stem_u` by `MTT_u`, giving a second chemo dose too soon catches `Stem_u` before it has recovered, causing cumulative bone-marrow collapse (`W_u < W_u_crit`) AND starving the tumor of cleanup macrophages (`Mac_i` in Eq. 11.6) and adaptive T-cell replenishment (`E_c` in Step 18a) via the normalized marrow ratio `W_marrow(t) / W_marrow0`.

**Symbol Intuition Table (Shared Across Equation 15.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `E_inhib_u(t)` | A, B | Fractional stem-cell division arrest (`[0, 1]`) | Rising toward `1` stalls stem-cell proliferation and deepens the delayed nadir; `0` leaves division uninhibited |
| `E_kill_u(t)` | A, B | Direct cytotoxic stem-cell killing rate (`1 / time`) | Higher values actively deplete `Stem_u` independently of rebound; `0` means purely cytostatic toxicity |
| `E_crs_u` | A | Sensitivity of bone-marrow stem cells to systemic CAR-T CRS storm (`h_CRS_eff`) | Positive values capture prolonged post-CAR-T cytopenias (ICAHT); `0` for gut/oral mucosa |
| `k_tr_u` | B, C | Maturation transit rate constant (`1 / time`) | Larger `k_tr_u` speeds pipeline transit and pulls the nadir earlier; smaller `k_tr_u` delays the nadir |
| `m_tr_u` | C | Number of intermediate maturation transit stages (integer `>= 1`) | More stages tighten and delay the maturation lag `MTT_u` before mature blood counts drop |
| `MTT_u` | C | Mean transit time `(m_tr_u + 1) / k_tr_u` through the maturation pipeline | Longer `MTT_u` pushes the clinical toxicity nadir further out after a dose |
| `k_circ_u` | C | Natural clearance / shedding rate of mature functional cells `W_u` (`1 / time`) | Smaller `k_circ_u` models long-lived mature pools (RBCs/platelets) that drop more gradually |
| `gamma_u` | B | Homeostatic rebound feedback exponent (`> 0`) | Higher `gamma_u` accelerates recovery and increases post-nadir overshoot; `0` turns off rebound |
| `eps_u` | B | Tiny positive safety floor on `W_u(t)` inside `max(W_u(t), eps_u)` | Prevents `W_u0 / 0` numerical blow-up if extreme test doses drive `W_u -> 0` |
| `W_u0` | B, C | Healthy baseline count of mature functional cells | Sets the equilibrium target and drives homeostatic rebound when `W_u(t) < W_u0` |
| `W_u_crit` | C | Clinical minimum safety floor for mature functional cells | Defines the hard safety constraint `W_u(t) >= W_u_crit` for treatment optimization |

---

#### Equation 15.2: Slow or Non-Dividing Healthy Organ Damage (`dDmg_org / dt`)

**Master equations:**

```text
h_org_q(t) = ( C_q(t, comp_org)^hill_org_q ) / ( EC50_org_q^hill_org_q + C_q(t, comp_org)^hill_org_q )

DmgRate_chem_org(t) = max( 0,
    Sum over q in Set_sub_dyn of [ kap_org_q * h_org_q(t) ]
  + Sum over q < r in Set_sub_dyn of [ kap_org_int_q,r * h_org_q(t) * h_org_r(t) ] )

DmgRate_irAE_org(t) = kap_irAE_org * ( E_c(t) / E_c0 )
                    * ( c_ctla_org * h_CTLA4(t, c) + c_pd1_org * h_PD1(t, c)
                        + c_dual_org * h_CTLA4(t, c) * h_PD1(t, c) )
                    * ( 1 - eta_dex_irAE * h_dex(t, c) )

DmgRate_off_org(t)  = kap_off_org * alpha_CAR_org * ( E_CAR_c(t) / (K_off_org + E_CAR_c(t)) )

DmgRate_crs_org(t)  = kap_crs_org * h_CRS_eff(t)
                    * ( 1 + c_car_bbb_org * ( E_CAR_c(t) / (K_bbb_org + E_CAR_c(t)) ) )

dDmg_org / dt = DmgRate_chem_org(t) + DmgRate_irAE_org(t) + DmgRate_off_org(t) + DmgRate_crs_org(t)
              - k_rep_org * Dmg_org(t)

Safety constraint:  Dmg_org(t) <= Dmg_org_max     for all t in [0, T] and all modeled organs org
```

**High-level structure:** `Rate of organ injury = (Part A: Chemo & toxic metabolites) + (Part B: Checkpoint autoimmune inflammation) + (Part C: CAR-T off-tumor attack) + (Part D: CRS / ICANS storm stress) - (Part E: Natural organ healing)`, normalized so `0` is completely healthy and `Dmg_org_max = 1` is the clinical dose-limiting threshold.

##### Part A - Direct Chemotherapy and Toxic Metabolite Injury (`DmgRate_chem_org`)

```text
DmgRate_chem_org(t) = max( 0, Sum kap_org_q * h_org_q(t) + Sum over q < r of kap_org_int_q,r * h_org_q(t) * h_org_r(t) )
```

- **Why this term exists:** Organs like heart (anthracyclines / doxorubicinol), kidneys (cisplatin), liver, and peripheral nerves (taxanes) suffer direct chemical injury rather than stem-cell maturation lag.
- **Why this math form:** Evaluating `h_org_q` at `comp_org = c` for well-perfused organs (heart, liver, kidney) and `comp_org = p_body` for slow-equilibrating peripheral nerves matches real exposure kinetics. Using organ-specific `EC50_org_q` and saturating Hill curves bounds injury rate cleanly, while pairwise `kap_org_int_q,r` (clamped by `max(0, ...)`) captures compounded two-drug organ toxicity without ever producing negative injury.
- **Edge case:** Setting `kap_org_q = 0` for non-toxic substances (or drugs that spare `org`) turns off that drug's contribution cleanly; replacing `h_org_q` with raw `C_q` recovers a linear cumulative AUC exposure model when saturation thresholds are unknown.

##### Part B - Checkpoint Inhibitor Autoimmune Injury (`DmgRate_irAE_org`)

```text
DmgRate_irAE_org(t) = kap_irAE_org * ( E_c(t) / E_c0 )
                    * ( c_ctla_org * h_CTLA4(t, c) + c_pd1_org * h_PD1(t, c)
                        + c_dual_org * h_CTLA4(t, c) * h_PD1(t, c) )
                    * ( 1 - eta_dex_irAE * h_dex(t, c) )
```

- **Why this term exists:** Systemic checkpoint inhibitors remove the immune system's self-tolerance brakes, causing autoimmune colitis (`gut`), pneumonitis (`lung`), hepatitis (`liver`), or myocarditis (`heart`) - the primary clinical dose limit of immunotherapy.
- **Why this math form:**
  - *Scaled by `E_c(t) / E_c0`:* Autoimmune organ attack requires circulating T cells (`E_c`); a deeply lymphodepleted patient experiences less T-cell-driven irAE, while an expanded systemic T-cell pool raises risk proportionally.
  - *Explicit dual-blockade synergy `c_dual_org * h_CTLA4 * h_PD1`:* Clinically, combining anti-CTLA-4 and anti-PD-1 triggers far higher severe irAE rates than adding the two single agents alone.
  - *Driven by central plasma `h_CTLA4(t, c)`, `h_PD1(t, c)` and suppressed by steroids `(1 - eta_dex_irAE * h_dex(t, c))`:* Directly captures both steroid rescue (`dex`) and the systemic-safety advantage of **direct intratumoral injection** (Step 10), which achieves high local tumor concentrations while keeping systemic `C_q(t, c)` low.
- **Edge case:** With no systemic checkpoint drugs (`h_CTLA4 = h_PD1 = 0`), `DmgRate_irAE_org = 0` identically.

##### Part C - CAR-T On-Target, Off-Tumor Organ Injury (`DmgRate_off_org`)

```text
DmgRate_off_org(t) = kap_off_org * alpha_CAR_org * ( E_CAR_c(t) / (K_off_org + E_CAR_c(t)) )
```

- **Why this term exists:** Unlike blood cancers (where target CD19 sits mainly on expendable B cells), solid-carcinoma surface markers are frequently expressed at low levels on vital healthy organs (such as lung, heart, or gut), creating potentially fatal on-target, off-tumor CAR-T attack.
- **Why this math form:** Multiplying by healthy organ target expression `alpha_CAR_org in [0, 1]` turns injury strictly off (`0`) on organs lacking the marker, while Michaelis-Menten saturation `E_CAR_c / (K_off_org + E_CAR_c)` caps injury rate realistically even if circulating CAR-T cells expand tenfold. Driving it via circulating blood CAR-T (`E_CAR_c`) automatically rewards locoregional intratumoral CAR-T delivery (Step 19), which keeps initial blood `E_CAR_c` lower than IV infusion.
- **Edge case:** If `alpha_CAR_org = 0` or no CAR-T cells are circulating (`E_CAR_c = 0`), `DmgRate_off_org = 0`.

##### Part D - CRS Organ Stress and Blood-Brain Barrier Breakdown (`DmgRate_crs_org`)

```text
DmgRate_crs_org(t) = kap_crs_org * h_CRS_eff(t) * ( 1 + c_car_bbb_org * ( E_CAR_c(t) / (K_bbb_org + E_CAR_c(t)) ) )
```

- **Why this term exists:** Severe systemic cytokine storms (`h_CRS_eff` from Step 16) cause capillary leak and stress across heart, kidney, and lungs - and specifically disrupt the blood-brain barrier (`org = neuro`), allowing circulating CAR-T cells to enter the CNS and trigger neurotoxicity (**ICANS**).
- **Why this math form:** `h_CRS_eff(t)` acts as the master gate (if tocilizumab or steroids keep `h_CRS_eff` near `0`, CRS organ injury shuts down). For `org = neuro`, setting `c_car_bbb_org > 0` amplifies CNS damage nonlinearly when high `h_CRS_eff` and high circulating `E_CAR_c` occur simultaneously; setting `c_car_bbb_org = 0` for non-CNS organs simplifies the term cleanly to `kap_crs_org * h_CRS_eff(t)`.
- **Edge case:** When `h_CRS_eff = 0`, even a massive circulating CAR-T pool (`E_CAR_c >> K_bbb_org`) causes zero BBB-breakdown ICANS damage here because the barrier stays intact.

##### Part E - Reversible Healing vs. Irreversible Cumulative Damage (`- k_rep_org * Dmg_org`)

```text
dDmg_org / dt = (Total injury rate from Parts A–D) - k_rep_org * Dmg_org(t)
```

- **Why this term exists:** Different healthy organs recover at dramatically different speeds - the liver regenerates substantially between cycles, kidneys and peripheral nerves heal very slowly, and anthracycline heart muscle damage is largely permanent over a patient's lifetime.
- **Why this math form:** One single first-order repair rate `k_rep_org >= 0` seamlessly spans the entire spectrum:
  - *`k_rep_org = 0`:* Purely irreversible lifetime cumulative damage (`Dmg_org` only ever rises, acting like a lifetime dose/AUC cap).
  - *`k_rep_org > 0`:* Exponential recovery between treatment cycles, guaranteeing `Dmg_org(t) >= 0` strictly (since `-k_rep_org * Dmg_org -> 0` as `Dmg_org -> 0`).
- **Edge case:** A patient with pre-existing organ injury or prior chemo starts with `Dmg_org(0) > 0`, immediately tightening the remaining safe headroom below `Dmg_org_max`.

**How the parts interact:** Adding Parts A–D inside one unified `Dmg_org` state per organ captures dangerous cross-modality collisions automatically - for example, hepatotoxic chemo (Part A) plus checkpoint hepatitis (Part B) plus radiation dose to the liver (`Step 20c`) all stack against the same `Dmg_liver <= Dmg_liver_max` ceiling and simultaneously feed into Equation 15.3.

**Symbol Intuition Table (Shared Across Equation 15.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Dmg_org(t)` | E | Current functional damage index of slow/non-dividing organ `org` | Approaching `Dmg_org_max` blocks further dosing and slows PK clearance for liver/kidney (Eq. 15.3); `0` = healthy |
| `Dmg_org_max` | E | Clinical failure ceiling for organ `org` (usually scaled to `1`) | Lower ceiling tightens the `Dmg_org(t) <= Dmg_org_max` safety cap and triggers PK clearance slowdown sooner |
| `kap_org_q` | A | Peak direct chemical/metabolite injury rate on organ `org` from substance `q` | Higher values accelerate chemical organ damage; `0` means substance `q` spares organ `org` |
| `kap_org_int_q,r` | A | 2-way organ-toxicity synergy (`> 0`) or antagonism (`< 0`) between `q` and `r` | Positive values compound organ injury under drug combinations; `0` leaves single-drug injuries purely additive |
| `kap_irAE_org` | B | Overall autoimmune irAE injury scale factor for organ `org` | Higher values make organ `org` more vulnerable to checkpoint autoimmunity; `0` spares organ `org` from irAEs |
| `c_ctla_org` | B | Single-agent anti-CTLA-4 autoimmune injury weight on organ `org` | Higher values worsen organ inflammation under anti-CTLA-4; `0` means anti-CTLA-4 alone does not cause irAE here |
| `c_pd1_org` | B | Single-agent anti-PD-1/PD-L1 autoimmune injury weight on organ `org` | Higher values worsen organ inflammation under anti-PD-1; `0` means anti-PD-1 alone does not cause irAE here |
| `c_dual_org` | B | Dual anti-CTLA-4 + anti-PD-1 autoimmune synergy weight on organ `org` | Large values heavily penalize simultaneous systemic anti-CTLA-4 + anti-PD-1 dosing; `0` removes dual synergy |
| `eta_dex_irAE` | B | Corticosteroid (`dex`) suppression efficiency against autoimmune inflammation | Closer to `1` means steroids rapidly halt irAE progression (while suppressing T cells in Step 18); `0` = steroid-refractory |
| `kap_off_org` | C | Peak CAR-T on-target, off-tumor injury rate on organ `org` | Higher values accelerate off-tumor damage from circulating `E_CAR_c`; `0` disables off-tumor injury |
| `alpha_CAR_org` | C | Healthy-organ expression level of the CAR target antigen (`[0, 1]`) | Higher values worsen off-tumor attack (and off-tumor CRS in Step 16); `0` completely spares organ `org` |
| `K_off_org` | C | Half-maximal circulating CAR-T pool (`E_CAR_c`) saturating off-tumor injury | Smaller values mean modest circulating CAR-T counts already cause near-peak off-tumor injury |
| `kap_crs_org` | D | Peak CRS cytokine-storm injury rate on organ `org` | Higher values make organ `org` more vulnerable to severe `h_CRS_eff`; `0` shields organ `org` from CRS stress |
| `c_car_bbb_org` | D | Blood-brain barrier disruption amplification factor for circulating CAR-T cells | Positive values (for `org = neuro`) create severe ICANS when CRS and high `E_CAR_c` coincide; `0` for non-CNS organs |
| `K_bbb_org` | D | Half-maximal circulating CAR-T pool (`E_CAR_c`) saturating BBB CNS amplification | Smaller values mean fewer circulating CAR-T cells are needed to trigger full ICANS amplification during CRS |
| `k_rep_org` | E | Natural organ healing / regeneration rate (`1 / time`) | `0` gives purely irreversible cumulative injury (heart); larger values allow faster inter-cycle recovery (liver) |

---

#### Equation 15.3: Organ-to-PK Clearance Feedback (`k_elim_q(t)`)

```text
k_elim_q(t) = max( k_elim_q_min,
                   k_elim_q0 * ( 1 - psi_liver_q * (Dmg_liver(t) / Dmg_liver_max)
                                   - psi_kidney_q * (Dmg_kidney(t) / Dmg_kidney_max) ) )
```

*(with `psi_liver_q >= 0`, `psi_kidney_q >= 0`, and `psi_liver_q + psi_kidney_q <= 1`)*

**Core idea:** As liver or kidney injury rises toward organ failure, the body's ability to clear drugs processed by those organs drops proportionally - creating a realistic clinical feedback loop where overdosing slows drug removal and causes exposure and toxicity to snowball.

**Why it is shaped this way:**
- **Normalized damage fractions `Dmg_liver / Dmg_liver_max` and `Dmg_kidney / Dmg_kidney_max`:** Scaling each organ's injury by its failure ceiling makes the feedback dimensionless and independent of whatever numerical scale you pick for `Dmg_org_max`.
- **Separate hepatic (`psi_liver_q`) and renal (`psi_kidney_q`) clearance weights with `psi_liver_q + psi_kidney_q <= 1`:** Every drug has its own elimination route:
  - *Hepatically cleared drugs* (e.g., doxorubicin, paclitaxel, irinotecan): high `psi_liver_q`, low/zero `psi_kidney_q`.
  - *Renally cleared drugs* (e.g., cisplatin, carboplatin, methotrexate): high `psi_kidney_q`, low/zero `psi_liver_q`.
  - *Monoclonal antibodies & cytokines* (`anti_PD1`, `anti_CTLA4`, `toci`): cleared via cellular catabolism and FcRn recycling rather than liver enzymes or kidney filtration, so `psi_liver_q = psi_kidney_q = 0` (`k_elim_q(t) = k_elim_q0` stays unchanged).
  - The leftover fraction `1 - psi_liver_q - psi_kidney_q` represents non-hepatic, non-renal clearance (spontaneous hydrolysis, plasma esterases, protein/cellular binding).
- **Strict positive floor `max(k_elim_q_min, ...)`:** During aggressive schedule-optimization searches, a trial dose might temporarily push `Dmg_liver > Dmg_liver_max`. Clamping below at `k_elim_q_min > 0` guarantees elimination rate `k_elim_q(t)` can never hit `0` or flip negative (which would make blood drug concentration explode exponentially to infinity).
- **Quasi-static step update:** Evaluating `k_elim_q(t)` from start-of-step organ damage in Step 21 (Step 1a) keeps Step 9's central PK ODE strictly linear in `Amt_q` over `[t, t + dt]`.

**Extreme-case checks:**
- *Healthy organs (`Dmg_liver = Dmg_kidney = 0`):* `k_elim_q(t) = k_elim_q0` (baseline healthy PK clearance).
- *Renal failure (`Dmg_kidney = Dmg_kidney_max`) on a 90% renally cleared drug (`psi_kidney_q = 0.9`, `psi_liver_q = 0`):* Clearance crashes to `10%` of baseline (or `k_elim_q_min`), raising blood AUC tenfold and rapidly triggering severe bone marrow and kidney failure unless the schedule backs off.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `k_elim_q0` | Healthy baseline central elimination rate of dynamic substance `q` | Directly sets drug blood half-life (`ln(2) / k_elim_q0`) when liver and kidneys are healthy |
| `psi_liver_q` | Fraction of drug `q`'s elimination handled by the liver (`psi_liver_q + psi_kidney_q <= 1`) | Larger values make drug `q`'s blood levels more vulnerable to liver injury; `0` for purely renal drugs or antibodies |
| `psi_kidney_q` | Fraction of drug `q`'s elimination handled by the kidneys (`psi_liver_q + psi_kidney_q <= 1`) | Larger values make drug `q`'s blood levels more vulnerable to kidney injury; `0` for purely hepatic drugs or antibodies |
| `Dmg_liver / Dmg_liver_max` | Fractional loss of liver clearance capacity | Rising toward `1` linearly reduces hepatic clearance inside `k_elim_q(t)`, creating an overdose toxicity spiral |
| `Dmg_kidney / Dmg_kidney_max` | Fractional loss of kidney clearance capacity | Rising toward `1` linearly reduces renal clearance inside `k_elim_q(t)`, creating an overdose toxicity spiral |
| `k_elim_q_min` | Strict positive floor on elimination rate (`> 0`) | Prevents zero or negative clearance during extreme optimization trials |

---

### Intuition for Step 16: Cytokine Release Syndrome (CRS) and Rescue Drugs

*[<- Back to Step 16 Equations](#step-16-cytokine-release-syndrome-crs-and-rescue-drugs)*

---

#### Equation 16.1: Global CAR-T Target Engagement and Macrophage Amplification (`Eng_CAR_tot`)

**Master equation:**

```text
Eng_CAR_tot(t) = Sum over i in Set_grid_active(t) of
                 [ E_CAR_iA(t) * ( N_CAR_pos_i(t) / (K_eng * V_geom_i + N_CAR_pos_i(t)) )
                   * ( 1 + b_mac_crs * ( Mac_i(t) / (K_mac_crs * V_geom_i + Mac_i(t)) ) ) ]
```

**High-level structure:** Sum across every 3D tumor box `i` to count how many active CAR-T cells are simultaneously bound to cancer targets (Part A), then amplify each box's inflammatory output according to how many local macrophages are sitting beside them ready to dump IL-6 into the bloodstream (Part B).

##### Part A - Saturating CAR-T Target Engagement (`E_CAR_iA * N_CAR_pos_i / (K_eng * V_geom_i + N_CAR_pos_i)`)

```text
E_CAR_iA(t) * ( N_CAR_pos_i(t) / (K_eng * V_geom_i + N_CAR_pos_i(t)) )
```

- **Why this term exists:** Resting CAR-T cells floating in an empty box do not trigger a cytokine storm - CRS only ignites when active CAR-T cells (`E_CAR_iA`) physically latch onto target-expressing cancer cells (`N_CAR_pos_i`).
- **Why this math form:**
  - *Michaelis-Menten target saturation:* One CAR-T cell can only engage a finite number of tumor targets at a time. When tumor burden is dense (`N_CAR_pos_i >> K_eng * V_geom_i`), the fraction saturates cleanly toward `1` (nearly `100%` of local active CAR-T cells are engaged); when the tumor shrinks (`N_CAR_pos_i -> 0`), engagement smoothly shuts off toward `0`.
  - *Why `K_eng * V_geom_i` instead of a plain constant `K_eng`:* Dividing numerator and denominator by `V_geom_i` turns the fraction into `(N_CAR_pos_i / V_geom_i) / (K_eng + N_CAR_pos_i / V_geom_i)`, which depends purely on local target cell **density**. Splitting 1 box into 8 divides `E_CAR_iA`, `N_CAR_pos_i`, and `V_geom_i` by 8 simultaneously, leaving `Eng_CAR_tot(t)` strictly invariant across octree splits and merges.
- **Edge case:** If all clones in box `i` lose the CAR target antigen (`alpha_CAR = 0`, so `N_CAR_pos_i = 0`), engagement drops to `0` immediately even if `E_CAR_iA` is huge.

##### Part B - Macrophage-Driven IL-6 Amplification (`1 + b_mac_crs * Mac_i / (K_mac_crs * V_geom_i + Mac_i)`)

```text
1 + b_mac_crs * ( Mac_i(t) / (K_mac_crs * V_geom_i + Mac_i(t)) )
```

- **Why this term exists:** Clinically, the massive IL-6 surge driving life-threatening CRS is produced mostly by bystander macrophages and monocytes activated by IFN-gamma from engaged CAR-T cells - not by the CAR-T cells alone.
- **Why this math form:**
  - *`1 + ...` baseline multiplier:* The `1` represents the baseline cytokine signal emitted directly by engaged CAR-T cells themselves; the `+ b_mac_crs * (...)` term adds the macrophage amplification cascade on top, capped at `(1 + b_mac_crs)` when macrophage density saturates (`Mac_i / V_geom_i >> K_mac_crs`).
  - *Octree invariance via `K_mac_crs * V_geom_i`:* Again converts `Mac_i` into local macrophage density (`Mac_i / V_geom_i`), ensuring grid refinement never distorts CRS severity.
- **Edge case:** If local macrophages were heavily depleted by prior chemotherapy (`Mac_i -> 0`), the multiplier collapses cleanly to `1` (baseline CAR-T-only signal without macrophage amplification).

**How the parts interact:** Because `Eng_CAR_tot(t)` scales with both tumor burden (`N_CAR_pos_i`) and macrophage infiltration (`Mac_i`, which itself surges in Eq. 11.6 as dead tumor debris piles up), a large tumor hit with a single massive CAR-T bolus creates a self-reinforcing CRS spike - explaining why debulking the tumor first or splitting CAR-T doses lowers storm risk dramatically.

**Symbol Intuition Table (Shared Across Equation 16.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `E_CAR_iA(t)` | A | Active (non-exhausted) CAR-T cell count inside box `i` (Step 19) | Scales CRS engagement linearly; exhausted `E_CAR_iX` cells do not drive CRS |
| `N_CAR_pos_i(t)` | A | Target-antigen-weighted cancer cell burden in box `i` (Step 19) | Higher tumor burden saturates engagement toward `1`; `0` (clearance or antigen escape) shuts off tumor CRS |
| `K_eng` | A | Target cancer cell density (`cells / volume`) for 50% CAR-T engagement | Lower `K_eng` means CAR-T cells stay fully engaged even at sparse tumor densities |
| `Mac_i(t)` | B | Local active macrophage count inside box `i` (Eq. 11.6) | More macrophages amplify IL-6 storm output up to `(1 + b_mac_crs)`-fold; `0` leaves baseline `1` |
| `b_mac_crs` | B | Max macrophage CRS amplification factor | Higher `b_mac_crs` makes myeloid-rich tumors far more prone to severe CRS; `0` turns off macrophage amplification (leaving baseline `1`) |
| `K_mac_crs` | B | Half-max macrophage density (`cells / volume`) for CRS amplification | Lower `K_mac_crs` triggers strong IL-6 amplification even with sparse macrophages; higher values require denser macrophage infiltration to saturate |

---

#### Equation 16.2: Systemic CRS Cytokine ODE (`dC_CRS / dt`)

**Master equation:**

```text
dC_CRS(t, c) / dt = ( 1 - eta_dex_crs * h_dex(t, c) )
                  * ( sigma_CRS * Eng_CAR_tot(t)
                      + sigma_CRS_off * E_CAR_c(t) * ( Sum over org of alpha_CAR_org )
                      + sigma_CRS_IL2 * h_IL2(t, c) * E_c(t) )
                  - k_clear_CRS * C_CRS(t, c)
```

**High-level structure:** `Rate of change of blood CRS cytokines = (Part B: Corticosteroid brake) * (Part A: Combined storm production from tumor CAR-T, off-tumor CAR-T, and high-dose IL-2) - (Part C: Natural blood clearance)`.

##### Part A - Three Parallel Cytokine-Storm Production Sources

```text
sigma_CRS * Eng_CAR_tot(t)
+ sigma_CRS_off * E_CAR_c(t) * ( Sum over org of alpha_CAR_org )
+ sigma_CRS_IL2 * h_IL2(t, c) * E_c(t)
```

- **Why this term exists:** Systemic cytokine storms can ignite from three distinct clinical pathways: (1) on-tumor CAR-T engagement amplified by macrophages (`Eng_CAR_tot`), (2) circulating CAR-T cells (`E_CAR_c`) bumping into target antigens weakly expressed on healthy organs (`alpha_CAR_org`), and (3) high-dose systemic IL-2 over-stimulating endogenous T cells (`E_c`, known clinically as capillary leak / cytokine syndrome).
- **Why this math form:** Adding the three independent biological production rates linearly lets one compact systemic state `C_CRS(t, c)` capture CRS across CAR-T monotherapy, combination CAR-T + IL-2, and off-tumor cross-reactivity. Note how the second term rewards **direct intratumoral CAR-T injection** (Step 19): keeping initial circulating `E_CAR_c` low cuts off-tumor CRS production immediately.
- **Edge case:** In pure chemotherapy or checkpoint-inhibitor regimens (`E_CAR_iA = E_CAR_c = 0`, `h_IL2 = 0`), all three sources equal `0` and `C_CRS` stays at `0`.

##### Part B - Corticosteroid Suppression of Cytokine Production (`1 - eta_dex_crs * h_dex`)

```text
( 1 - eta_dex_crs * h_dex(t, c) )
```

- **Why this term exists:** Systemic corticosteroids like dexamethasone (`q = dex` in Category 1 PK) act directly on immune cells to shut down transcription and release of inflammatory cytokines (IL-6, IFN-gamma) when CRS escalates or becomes steroid-requiring.
- **Why this math form:** Because `eta_dex_crs in [0, 1]` and `h_dex(t, c) in [0, 1]`, the multiplier `(1 - eta_dex_crs * h_dex)` stays strictly in `[0, 1]`, smoothly dialing cytokine production down without ever turning production negative. Unlike tocilizumab (Equation 16.3), dexamethasone acts *upstream* on production - which lowers raw `C_CRS(t, c)` directly, at the clinical trade-off that `h_dex` also suppresses T-cell and CAR-T proliferation in Steps 18 and 19.
- **Edge case:** With no steroids (`h_dex = 0`), the factor equals `1` (unblocked production); at saturating steroid dose (`h_dex -> 1`), production drops to fraction `(1 - eta_dex_crs)`.

##### Part C - Natural Blood Cytokine Clearance (`- k_clear_CRS * C_CRS`)

```text
- k_clear_CRS * C_CRS(t, c)
```

- **Why this term exists:** Inflammatory cytokines have finite half-lives in blood plasma (hours to a day) and clear naturally once the triggering CAR-T / macrophage activation subsides or steroids turn off production.
- **Why this math form:** First-order decay `-k_clear_CRS * C_CRS` guarantees `C_CRS(t, c) >= 0` strictly and creates a realistic delay between shutting down cytokine release and seeing blood storm levels fall back to baseline.
- **Edge case:** If all sources drop to `0`, `C_CRS(t, c)` decays exponentially with half-life `ln(2) / k_clear_CRS`.

**How the parts interact:** `C_CRS(t, c)` tracks the running balance between storm ignition (Part A) and plasma clearance (Part C). If CAR-T cells expand rapidly inside a large macrophage-rich tumor, Part A overwhelms Part C and `C_CRS` climbs sharply - forcing either proactive steroid suppression (Part B, which dampens CAR-T expansion too) or downstream receptor blockade with tocilizumab (Equation 16.3).

**Symbol Intuition Table (Shared Across Equation 16.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `sigma_CRS` | A | Blood CRS cytokine release rate per engaged tumor CAR-T unit | Higher values make on-tumor CAR-T killing trigger steeper CRS spikes; `0` disables tumor-driven CRS |
| `sigma_CRS_off` | A | Off-tumor CRS cytokine release rate per circulating CAR-T cell | Higher values amplify systemic CRS triggered outside the tumor; `0` disables off-tumor CRS release |
| `alpha_CAR_org` | A | Healthy-organ CAR target antigen expression level | Non-zero values let circulating `E_CAR_c` spark off-tumor CRS; `0` prevents off-tumor engagement on organ `org` |
| `sigma_CRS_IL2` | A | Cytokine-storm release rate when high-dose systemic IL-2 activates `E_c` | Captures high-dose IL-2 toxicity; `0` if IL-2 is unused or non-storm-inducing |
| `eta_dex_crs` | B | Maximum steroid suppression efficiency on CRS cytokine production | Closer to `1` lets steroids strongly shut down raw `C_CRS` production; `0` makes CRS production insensitive to steroids |
| `h_dex(t, c)` | B | Saturating Hill signal of systemic blood corticosteroid (`dex`) | Higher values directly cut raw `C_CRS` generation (while also throttling T/CAR-T growth in Steps 18–19); `0` when no steroids are given |
| `k_clear_CRS` | C | Natural plasma clearance rate of CRS inflammatory cytokines (`1 / time`) | Larger values clear a storm faster once triggers stop; smaller values prolong systemic exposure |

---

#### Equation 16.3: Tocilizumab Receptor Blockade, Effective CRS Severity, and Safety Cap (`C_CRS_eff`, `h_CRS_eff`)

```text
C_CRS_eff(t, c) = C_CRS(t, c) * ( 1 - eta_toci * h_toci(t, c) )
h_CRS_eff(t)    = ( C_CRS_eff(t, c)^hill_crs ) / ( EC50_crs^hill_crs + C_CRS_eff(t, c)^hill_crs )

Safety constraint:  C_CRS_eff(t, c) <= C_CRS_max     for all t in [0, T]
```

**Core idea:** Tocilizumab (`q = toci`) does not remove cytokines from the blood - it plugs IL-6 receptors on host organs so only the unblocked fraction `C_CRS_eff` actually harms bone marrow, brain, and vital organs, allowing doctors to calm CRS without shutting down CAR-T tumor killing.

**Why it is shaped this way:**
- **Downstream multiplier `1 - eta_toci * h_toci(t, c)` on `C_CRS` (not inside `dC_CRS / dt`):** This captures a real pharmacological subtlety of tocilizumab: because it blocks IL-6 *receptors* rather than halting IL-6 *secretion*, raw blood IL-6 (`C_CRS`) stays elevated (or keeps rising) while the tissue-damaging signal felt by host organs (`C_CRS_eff`) drops immediately by up to fraction `eta_toci` - and crucially, `h_toci` never appears in Step 19's CAR-T proliferation or killing equations, preserving full anti-tumor efficacy.
- **Saturating Hill severity curve `h_CRS_eff(t) in [0, 1]`:** Converts `C_CRS_eff` into a bounded dimensionless severity index centered around `EC50_crs` with steepness `hill_crs`, which plugs directly into Step 15a (bone-marrow CRS hematotoxicity `E_crs_u * h_CRS_eff`) and Step 15b (organ stress and CNS blood-brain barrier breakdown `DmgRate_crs_org`).
- **Hard clinical safety constraint `C_CRS_eff(t, c) <= C_CRS_max`:** Gives the future treatment-schedule optimizer an explicit ceiling that governs split CAR-T dosing, IV vs. intratumoral route selection, and the exact timing of tocilizumab vs. dexamethasone rescue.

**Extreme-case checks:**
- *No tocilizumab (`h_toci = 0`):* `C_CRS_eff(t, c) = C_CRS(t, c)` (full unshielded cytokine storm hits host organs).
- *Full tocilizumab blockade (`h_toci -> 1`) with imperfect blockade (`eta_toci < 1`, e.g., non-IL-6 cytokines like IFN-gamma / IL-1 still active):* `C_CRS_eff` drops to `(1 - eta_toci) * C_CRS`. If a massive storm still pushes `(1 - eta_toci) * C_CRS > C_CRS_max`, tocilizumab alone is not enough and the model naturally requires adding dexamethasone (`h_dex` in Eq. 16.2) - matching real clinical CRS rescue protocols!

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `eta_toci` | Max IL-6R blockade efficiency (`[0, 1]`) | Higher values slash `C_CRS_eff` more strongly without weakening CAR-T kill; `< 1` leaves residual non-IL-6 storm; `0` disables blockade |
| `h_toci(t, c)` | Blood tocilizumab Hill signal (`[0, 1]`) | Higher values activate IL-6R blockade toward `eta_toci` immediately; `0` leaves `C_CRS_eff = C_CRS` unshielded |
| `C_CRS_eff(t, c)` | Effective tissue-damaging CRS cytokine level felt by host organs | Drives `h_CRS_eff` and is bounded by `C_CRS_max`; stays lower than raw `C_CRS` while tocilizumab is onboard |
| `EC50_crs` | Half-maximal CRS severity concentration | Lower values mean marrow and CNS toxicity activate at milder storms; higher values delay organ injury |
| `hill_crs` | Hill steepness exponent for CRS severity | Higher values turn a gradual toxicity ramp into an abrupt threshold around `EC50_crs` |
| `h_CRS_eff(t)` | Bounded `[0, 1]` systemic CRS severity signal | Directly drives Step 15a marrow suppression (`E_crs_u`) and Step 15b organ/ICANS damage (`kap_crs_org`) |
| `C_CRS_max` | Clinical safety ceiling on effective CRS intensity | Tighter cap forces split CAR-T dosing, intratumoral delivery, or earlier tocilizumab/steroid rescue |

---

### Intuition for Step 17: Active Drug Metabolites and Cellular Byproducts

*[<- Back to Step 17 Equations](#step-17-active-drug-metabolites-and-cellular-byproducts)*

---

#### Equation 17.1: Active and Toxic Drug Metabolites - Systemic Cascade (`MetabIn_q`) and Local Prodrug Activation (`Prod_q`)

**Master equations:**

```text
Case 1 - Systemic (hepatic/central) parent-to-metabolite cascade (q in Set_sub_dyn):
  MetabIn_q(t) = Sum over r in Set_sub_dyn of [ frac_met(r -> q) * k_elim_r(t) * Amt_r(t, c) ]
  (Constraint: Sum over q of frac_met(r -> q) <= 1; multiply by MW_q / MW_r if using mass units)

Case 2 - Local tumor-activated prodrug conversion (q in Set_sub_endo, C_homeo_q = 0):
  Prod_q(t, i) = Sum over r in Set_sub_dyn of [ frac_loc(r -> q, h_O2(t, i)) * k_act_r(i) * Amt_r(t, i) ]
  (Constraint: k_act_r(i) <= k_bind_r(i); e.g., hypoxia-activated: frac_loc = frac_max(r -> q) * (1 - h_O2(t, i)))
```

**High-level structure:** Track *only* chemically active or organ-toxic breakdown products - skipping inert waste completely - by tapping directly into the parent drug's elimination stream in blood (Part A) or its local cellular uptake stream inside tumor boxes (Part B).

##### Part A - Systemic Hepatic Parent-to-Metabolite Cascade (`MetabIn_q`)

```text
MetabIn_q(t) = Sum over r in Set_sub_dyn of [ frac_met(r -> q) * k_elim_r(t) * Amt_r(t, c) ]
```

- **Why this term exists:** Many clinical oncology drugs either do not work until the liver activates them (prodrugs like irinotecan -> SN-38 or capecitabine -> 5-FU) or produce long-lived toxic byproducts that injure healthy organs even after the parent drug clears (like cardiotoxic doxorubicinol or bladder-toxic acrolein). Conversely, inactive waste excreted in urine/bile never touches any hazard or organ equation, so modeling it is unnecessary - `k_elim_r(t)` already removes it.
- **Why this math form:**
  - *Tapping directly into `k_elim_r(t) * Amt_r(t, c)`:* Because `k_elim_r(t) * Amt_r(t, c)` is the exact rate at which parent drug `r` disappears from central blood `c` (Step 9), multiplying by `frac_met(r -> q) in [0, 1]` diverts that exact fraction into active metabolite `q` while keeping the Category 1 PK ODE system strictly linear over `[t, t + dt]`.
  - *Mass/molar conservation (`Sum over q of frac_met(r -> q) <= 1`):* Guarantees you never create more metabolite molecules than parent molecules eliminated; the remaining fraction `1 - Sum_q frac_met(r -> q)` is inert excretion and dropped. (In mass units rather than molar units, scaling by `MW_q / MW_r` keeps exact stoichiometry.)
  - *Organ-feedback note:* If a drug relies heavily on liver conversion alongside kidney excretion, splitting `k_elim_r(t)` into hepatic + renal + other parts lets `Dmg_liver(t)` (Step 15c) specifically reduce hepatic prodrug activation.
- **Edge case:** Protein immunotherapies (`anti_PD1`, `anti_CTLA4`, `IL2`, `toci`) break down into ordinary amino acids rather than active small-molecule metabolites, so `frac_met(r -> q) = 0` cleanly decouples them; at very high doses where liver enzymes saturate, linear conversion can be swapped for a saturable Michaelis-Menten rate.

##### Part B - Local Tumor-Activated Prodrug Conversion (`Prod_q`)

```text
Prod_q(t, i) = Sum over r in Set_sub_dyn of [ frac_loc(r -> q, h_O2(t, i)) * k_act_r(i) * Amt_r(t, i) ]
```

- **Why this term exists:** Hypoxia-activated prodrugs (like evofosfamide) and locally enzyme-activated drugs are engineered to stay harmless in healthy, well-oxygenated blood and turn cytotoxic *only* inside oxygen-starved tumor interiors (`Set_Np`) - the exact sanctuaries where standard chemotherapy and radiation struggle.
- **Why this math form:**
  - *Sub-rate constraint `k_act_r(i) <= k_bind_r(i)`:* Local activation draws from the parent drug's local cellular uptake/binding sink `k_bind_r(i)` in Step 9, ensuring a box can never activate more parent drug than it actually consumes.
  - *Oxygen-gated yield `frac_loc(r -> q, h_O2)`:* Writing `frac_loc = frac_max(r -> q) * (1 - h_O2(t, i))` turns conversion nearly off (`~0`) in normoxic well-perfused boxes (`h_O2` near `1`) and ramps it to full strength inside hypoxic `Set_Np` cores (`h_O2 -> 0`).
  - *Category 3 placement (`C_homeo_q = 0`):* Short-lived locally activated metabolites act inside their home box and nearby neighbors via Step 9's Category 3 ODE (inheriting diffusion, fluid drag, and blood washout automatically). If a locally activated metabolite survives long enough in blood to cause systemic toxicity, it simply moves to Category 1 with washout return into `c` (matching Step 10).
- **Edge case:** In well-oxygenated healthy margin boxes (`h_O2 -> 1`), a hypoxia-activated prodrug yields `Prod_q -> 0`, automatically sparing healthy tissue without needing separate spatial masks.

**How the parts interact:** Because active systemic metabolites (`Case 1`) and locally activated prodrugs (`Case 2`) live directly inside the existing substance vector `Amt_q`, they require zero new transport or PD machinery - they automatically inherit fixed-box `AV_q`, diffusion `k_diff_q`, convective drag `rf_q`, octree split/merge conservation, PD Hill hazards (Step 7), and organ toxicity (Step 15).

**Symbol Intuition Table (Shared Across Equation 17.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `frac_met(r -> q)` | A | Fraction of eliminated parent drug `r` converted centrally into metabolite `q` | Larger values generate higher systemic peak of `q` (delayed behind parent `r`); `0` for inert breakdown or protein antibodies |
| `k_elim_r(t)` | A | Organ-dependent systemic elimination rate of parent drug `r` (Step 15c) | Scales how fast parent drug `r` turns over into metabolite `q` in blood `c` |
| `MetabIn_q(t)` | A | Total systemic metabolic production rate entering `dAmt_q(t, c) / dt` (Step 9) | Acts as an internal blood infusion of `q` driven by parent drug `r`; `0` for parent drugs |
| `k_act_r(i)` | B | Local cellular activation rate constant of parent prodrug `r` in box `i` (`<= k_bind_r(i)`) | Faster local enzyme/uptake activation raises local metabolite `q`; `0` if box lacks activating cells/enzymes |
| `frac_loc(r -> q, h_O2)` | B | Oxygen-dependent conversion yield from parent `r` to active metabolite `q` | For hypoxia-activated prodrugs (`frac_max * (1 - h_O2)`), spikes in hypoxic `Set_Np` cores and drops near `0` in normoxic tissue |
| `Prod_q(t, i)` | B | Local generation rate of short-lived metabolite `q` fed into Category 3 PK | Drives localized tumor killing inside target boxes while blood washout keeps systemic levels low |

---

#### Equation 17.2: Lumped Metabolic Acidosis Field (`Prod_acid`)

```text
Prod_acid(t, i) = Sum over s in Set_live of
                  [ p_acid_s * ( 1 + g_hyp_acid_s * ( 1 - h_O2(t, i) ) ) * N_i,s(t) ]
```

*(Solved across all boxes via Step 9 Category 3 ODE with buffered arterial blood baseline `C_homeo_acid > 0`, `k_decay_acid = 0`, and `k_bind_acid(i) = 0`.)*

**Core idea:** Rather than modeling dozens of individual glycolytic metabolites separately, lump cellular acid export (lactic acid / `H+`) into one Category 3 field driven by baseline aerobic fermentation (the Warburg effect) plus an oxygen-shortage surge (the Pasteur effect), balanced against blood pH buffering.

**Why it is shaped this way:**
- **`p_acid_s * ( 1 + g_hyp_acid_s * (1 - h_O2(t, i)) )`:** The `1` inside the parentheses captures the **Warburg effect** - many cancer clones run aerobic glycolysis and export acid (`p_acid_s > 0`) even when oxygen is plentiful, whereas healthy cells have low `p_acid_s`. The `+ g_hyp_acid_s * (1 - h_O2)` term captures the **Pasteur effect** - whenever local oxygen drops (`1 - h_O2` rises toward `1`), cells switch heavily to anaerobic glycolysis and multiply acid output by up to `(1 + g_hyp_acid_s)`-fold.
- **Linear sum over `N_i,s(t)` with start-of-step `h_O2(t, i)`:** Summing linearly across cell counts makes `Prod_acid(t, i)` strictly extensive (conserved identically when boxes split or merge in Step 14), and holding `h_O2(t, i)` quasi-static at start-of-step `t` keeps Step 9's Category 3 transport ODE strictly linear in `Amt_acid`.
- **Category 3 buffering (`C_homeo_acid > 0`, `k_decay_acid = 0`, `k_bind_acid = 0`):** Protons do not spontaneously decay away (`k_decay_acid = 0`); instead, circulating blood buffers tissue pH back toward normal arterial baseline `C_homeo_acid` via `-k_vasc_acid(i) * (Amt_acid - C_homeo_acid * AV_acid)`. In well-perfused `Set_Nc`, strong blood washout keeps acidity mild; in poorly perfused hypoxic `Set_Np` cores, low `k_vasc_acid` plus high `1 - h_O2` causes severe acidosis.
- **Multi-module downstream hooks:** Through its centered Hill responses (`dh_acid`, `h_add_acid` from Step 7a), `acid` simultaneously accelerates MMP collagen digestion (`beta_deg_acid > 0` in Eq. 11.3), injures healthy stromal cells and neutralizes weak-base chemo drugs via 2-way interactions (Step 7b), and drives endogenous T-cell and CAR-T exhaustion (`c_acid_exh`, `c_acid_CAR` in Steps 18–19).

**Extreme-case checks:**
- *Healthy well-perfused margin (`p_acid_s` tiny, `h_O2 ~ h_ref_O2`, high `k_vasc_acid`):* `C_acid(t, i)` stays at `C_homeo_acid`, giving `dh_acid = 0` and `h_add_acid = 0` (zero fake acid toxicity or T-cell exhaustion at normal blood pH).
- *Crowded hypoxic tumor core (`h_O2 -> 0`, `k_vasc_acid ~ 0`, large `N_cancer_i`):* Acid export surges to `p_acid_s * (1 + g_hyp_acid_s) * N_i,s`, creating an acidic fortress that suppresses T cells and erodes surrounding healthy tissue at the rim.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `p_acid_s` | Baseline aerobic acid/lactate secretion rate per cell of state `s` (Warburg effect) | Higher values make clone `s` acidify even well-oxygenated tissue; low for healthy stromal cells |
| `g_hyp_acid_s` | Hypoxic glycolysis amplification factor for state `s` (Pasteur effect) | Higher values produce a sharp acid surge as `h_O2 -> 0`; `0` makes acid output independent of oxygen |
| `1 - h_O2(t, i)` | Local oxygen-shortage driver (`0` at full O2 saturation, `1` in anoxia) | Couples Category 2 oxygen depletion directly into Category 3 metabolic acidosis |
| `C_homeo_acid` | Physiological arterial blood acid/pH baseline (`> 0`) | Sets blood buffering target in Step 9 and the neutral zero-stress reference `h_ref_acid` in Step 7a |

---

#### Equation 17.3: Lumped Necrotic Lysis and Senescence SASP Field (`Prod_lysis`)

**Master equation:**

```text
Prod_lysis(t, i) = ( 1 / dt ) * Sum over s in Set_live, mode of
                     [ sigma_lysis(mode) * TrueDeath_i,s(t, mode) * cellSize_i,s(t) ]
                 + Sum over s in Set_sen of [ sigma_sasp_s * N_i,s(t) ]
```

*(Solved across all boxes via Step 9 Category 3 ODE with `C_homeo_lysis = 0` and natural enzymatic decay `k_decay_lysis > 0`.)*

**High-level structure:** `Local bystander/alarm signal production = (Part A: Acute intracellular spill from dying cells, weighted by death mode and cell size) + (Part B: Steady inflammatory broadcast from living senescent cells)`.

##### Part A - Volume- and Mode-Weighted Death Release (`(1 / dt) * Sum sigma_lysis * TrueDeath * cellSize`)

```text
( 1 / dt ) * Sum over s in Set_live, mode of
  [ sigma_lysis(mode) * TrueDeath_i,s(t, mode) * cellSize_i,s(t) ]
```

- **Why this term exists:** When cells die violently - especially by necrosis, ablation, or cytotoxic lysis - their membranes rupture and dump intracellular toxins, potassium, ATP, and alarm molecules (**DAMPs** like HMGB1) into surrounding tissue, causing bystander damage to nearby cells while calling in macrophages and T cells.
- **Why this math form:**
  - *`1 / dt` rate conversion:* `TrueDeath_i,s * cellSize_i,s` is a discrete volume of cells killed during the previous step `[t - dt, t]`. Dividing by `dt` converts that discrete burst into a continuous release rate (`amount / time`) that integrates cleanly inside Step 9's Category 3 ODE over `[t, t + dt]` (so total signal released per dead cell is independent of timestep size `dt`).
  - *Lagged `TrueDeath_i,s(t, mode)` (excluding dividing parents):* Using the most recently completed step's true death counts breaks any circular dependency between Step 21's PK ODEs (Step 1a) and Markov draws (Step 2), guarantees dividing parents never emit death toxins, and stays strictly conserved across octree splits/merges (Step 14).
  - *Multiplying by `cellSize_i,s(t)` and `sigma_lysis(mode)`:* Larger swollen cells hold more intracellular material than small cells. Setting `sigma_lysis(necrosis) >> sigma_lysis(apoptosis)` captures the sharp biological contrast between messy membrane rupture (huge DAMP/toxin spill) and neat apoptotic packaging (minimal spill).
- **Edge case:** When no cells died in the previous step (`TrueDeath_i,s = 0`), Part A equals `0` and any prior lysis cloud decays away naturally at rate `k_decay_lysis` and blood washout `k_vasc_lysis`.

##### Part B - Continuous Senescence SASP Secretion (`Sum over s in Set_sen of sigma_sasp_s * N_i,s`)

```text
Sum over s in Set_sen of [ sigma_sasp_s * N_i,s(t) ]
```

- **Why this term exists:** Senescent cells (`phase = sen`, stored in `Set_sen`) permanently stop dividing, yet they stay alive and metabolically active - continuously secreting a cocktail of inflammatory cytokines (**SASP**) that can alter drug resistance, attract immune cells, or drive chronic local inflammation long after chemotherapy stops.
- **Why this math form:** Summing `sigma_sasp_s * N_i,s(t)` directly over all live senescent states gives a steady continuous source rate (`amount / time`) that persists as long as senescent cells remain alive in box `i`, and scales extensively across octree splits and merges.
- **Edge case:** Setting `sigma_sasp_s = 0` cleanly turns off SASP secretions so `Prod_lysis` reflects purely acute cell-death spills.

**How the parts interact:** Feeding `Prod_lysis` into Step 9's Category 3 ODE with `C_homeo_lysis = 0` and `k_decay_lysis > 0` creates a localized, diffusing chemical halo around necrotic cores, post-ablation/post-radiation kill zones, and senescent pockets. Its Hill signal `h_lysis(t, i)` pulls double duty across the model: driving bystander damage and SASP-mediated resistance in Step 7, recruiting cleanup macrophages (`eta_Mac_lys`, Eq. 11.6), and attracting and chemotactically steering adaptive T cells and CAR-T cells (`eta_T`, `chi_T`, `eta_CAR_inf`, `chi_CAR` in Steps 18–19).

**Symbol Intuition Table (Shared Across Equation 17.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `TrueDeath_i,s(t, mode)` | A | Lagged count of state `s` cells that truly died via `mode` in `[t - dt, t]` | Drives acute lysis/DAMP spikes immediately following chemo, immune kill, ablation, or radiation |
| `cellSize_i,s(t)` | A | Pre-death physical volume of dying state `s` cells in box `i` | Swollen pre-necrotic cells release proportionally larger intracellular toxin/DAMP loads |
| `sigma_lysis(mode)` | A | Lysis/DAMP signal released per unit dead cell volume for death pathway `mode` | High for `necrosis`/`ablation_necrosis`/`immune_lysis`, low for quiet `apoptosis`; `0` silences that mode |
| `1 / dt` | A | Discrete-to-continuous step conversion factor | Keeps total signal released per dead cell strictly invariant to timestep size `dt` |
| `sigma_sasp_s` | B | Steady SASP cytokine secretion rate per live senescent cell (`s in Set_sen`) | Larger values maintain a persistent chronic inflammatory cloud even without active cell death; `0` disables SASP |
| `k_decay_lysis` | A, B | Natural enzymatic breakdown rate of spilled toxins/DAMPs/SASP in Step 9 | Controls how quickly the lysis cloud clears and how far it diffuses before fading out |

---

### Intuition for Step 18: Endogenous Adaptive Immune System (T Cells)

*[<- Back to Step 18 Equations](#step-18-endogenous-adaptive-immune-system-t-cells)*

---

#### Equation 18.1: Global Immunogenic Antigen Presentation (`Ag_tot`)

**Master equation:**

```text
Ag_tot(t) = Ag_vac_sys(t)
          + ( 1 / dt ) * Sum over i in Set_grid_active(t) of
            [ ( 1 + b_apc * ( Mac_i(t) / (K_apc * V_geom_i + Mac_i(t)) ) + b_adj * h_adj(t, i) )
              * Sum over s in Set_cancer, mode of ( alpha_imm(clone(s)) * w_imm(mode) * TrueDeath_i,s(t, mode) ) ]
```

**High-level structure:** `Global antigen priming signal = (Part A: External cancer vaccines) + (Part B: Immunogenic dead cancer cells summed across all 3D boxes, amplified locally by macrophages and intratumoral adjuvants)`.

##### Part A - External Vaccine Signal & Clone-/Mode-Weighted Tumor Death Stream

```text
Ag_vac_sys(t)
+ ( 1 / dt ) * Sum over i of [ (...) * Sum over s in Set_cancer, mode of ( alpha_imm(clone(s)) * w_imm(mode) * TrueDeath_i,s(t, mode) ) ]
```

- **Why this term exists:** Adaptive T cells in lymph nodes cannot learn to hunt a tumor just because live cancer cells exist quietly inside a mass - they prime when dying cancer cells shed recognizable antigens (or when a systemic mRNA/peptide vaccine `Ag_vac_sys` delivers those antigens directly).
- **Why this math form:**
  - *Restricted to `Set_cancer` with `TrueDeath_i,s(t, mode)` (lagged from `[t - dt, t]`):* Excludes resident healthy cells (self-tolerance) and dividing parent cells, while using the previous step's realized deaths breaks any circular loop between Step 21's immune ODEs (Step 1b) and Markov draws (Step 2). Dividing by `dt` converts discrete death counts into a step-size-invariant rate (`antigen-cells / time`).
  - *Double weighting `alpha_imm(clone(s)) * w_imm(mode)`:* Captures two independent biological gates. First, a clone's visibility `alpha_imm` governs how foreign its antigens look (clones mutating toward `alpha_imm -> 0` hide from priming). Second, death pathway weight `w_imm(mode)` is high for violent/immunogenic deaths (`necrosis`, `ablation_necrosis`, `rad_death`, `immune_lysis`) and low for quiet `apoptosis` - directly linking ablation, radiation, and CAR-T killing to systemic **abscopal / epitope-spreading** T-cell priming.
- **Edge case:** If all tumor cells die quietly (`w_imm(apoptosis) ~ 0`) or lose antigenicity (`alpha_imm = 0`), tumor-driven priming drops near `0` unless an external vaccine (`Ag_vac_sys > 0`) supplies priming independently.

##### Part B - Scale-Invariant Macrophage APC and Adjuvant Multiplier

```text
( 1 + b_apc * ( Mac_i(t) / (K_apc * V_geom_i + Mac_i(t)) ) + b_adj * h_adj(t, i) )
```

- **Why this term exists:** Dead tumor debris primes T cells far more strongly when local macrophages / antigen-presenting cells (`Mac_i`) gobble up the debris and carry it to lymph nodes, or when an intratumoral vaccine adjuvant (`q = adj`) fires up local innate cross-presentation.
- **Why this math form:**
  - *`1 + ...` structure:* The `1` represents baseline antigen drainage via tissue lymphatics and resident dendritic cells even when macrophages are scarce; macrophage assistance saturates cleanly at `+ b_apc`, and adjuvant activation adds up to `+ b_adj`.
  - *`K_apc * V_geom_i` in the denominator:* Dividing top and bottom by `V_geom_i` makes the macrophage boost a pure function of local macrophage **density** (`Mac_i / V_geom_i`). Splitting 1 box into 8 divides `Mac_i`, `V_geom_i`, and `TrueDeath_i,s` by 8 together, leaving `Ag_tot(t)` strictly invariant under octree splits and merges.
- **Edge case:** Heavy myelosuppressive chemo that depletes `Mac_i` (Eq. 11.6) strips away the `b_apc` boost, naturally modeling how toxic chemo weakens immune priming even while killing tumor cells.

**How the parts interact:** `Ag_tot(t)` acts as the bridge from 3D spatial killing (chemo, radiation, cryoablation, or CAR-T) up to systemic immune memory: violent local killing inside macrophage-rich boxes floods `Ag_tot(t)`, expanding the central hunter pool `E_c(t)` in Equation 18.2 to hunt down surviving clones across the entire tumor.

**Symbol Intuition Table (Shared Across Equation 18.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Ag_vac_sys(t)` | A | External systemic cancer vaccine antigen signal | Primes `E_c(t)` even without tumor cell death; `0` when no vaccine is given |
| `alpha_imm(clone(s))` | A | Antigenicity / immune visibility of cancer clone `clone(s)` | Higher values make clone `s` strongly immunogenic; `0` hides clone `s` from priming and T-cell kill |
| `w_imm(mode)` | A | Immunogenicity weight of death pathway `mode` | High for necrosis/ablation/radiation/immune lysis; low for quiet apoptosis |
| `b_apc` | B | Maximum macrophage cross-presentation fold-boost | Higher `b_apc` makes macrophage presence critical for priming; `0` decouples macrophages from `Ag_tot` |
| `K_apc` | B | Half-maximal macrophage density (`cells / volume`) for antigen presentation | Lower `K_apc` lets fewer macrophages saturate the boost; higher `K_apc` requires denser macrophage infiltration for full priming |
| `b_adj` | B | Maximum fold-boost in local antigen presentation from an adjuvant | Higher `b_adj` strongly amplifies local tumor-death priming inside an injected depot; `0` disables the adjuvant boost |
| `h_adj(t, i)` | B | Local saturating Hill signal (`[0, 1]`) of the vaccine adjuvant in box `i` | Rising toward `1` activates the full `b_adj` boost inside the depot; `0` outside the depot or without adjuvant |

---

#### Equation 18.2: Systemic Adaptive T-Cell Pool (`dE_c / dt`)

**Master equations:**

```text
L_total_c(t)     = E_c(t) + E_CAR_c(t) + E_CAR_mem(t)
f_niche(t)       = max( 0, 1 - L_total_c(t) / L_niche_max )

rho_prime_eff(t) = rho_prime_0 * ( 1 + g_CTLA4 * h_CTLA4(t, c) + g_IL2_c * h_IL2(t, c) )
                 * ( 1 - eta_dex_T * h_dex(t, c) )

d_E_chemo(C_vec(t, comp)) = max( 0,
    Sum over q in Set_sub_dyn of [ Add_E_q * h_E_q(t, comp) ]
  + Sum over q < r in Set_sub_dyn of [ Add_E_int_q,r * h_E_q(t, comp) * h_E_r(t, comp) ] )

dE_c / dt = s_E * ( W_marrow(t) / W_marrow0 )
          + rho_prime_eff(t) * E_c(t) * ( Ag_tot(t) / (K_ag + Ag_tot(t)) ) * f_niche(t)
          - ( d_E0 + d_E_chemo(C_vec(t, c)) ) * E_c(t)
          - Sum over i in Set_grid_active(t) of Influx_T_i(t)
          + Sum over i in Set_grid_active(t) of Efflux_T_i(t)
```

**High-level structure:** `Rate of change of circulating tumor-reactive T cells = (Part A: Bone-marrow replenishment & shared lymphoid niche) + (Part B: Immunotherapy-modulated antigen priming) + (Part C: Net blood-to-tumor trafficking minus natural turnover and chemo lymphodepletion)`.

##### Part A - Marrow-Coupled Replenishment and Shared Lymphoid Niche (`f_niche`)

```text
s_E * ( W_marrow(t) / W_marrow0 )
L_total_c(t) = E_c(t) + E_CAR_c(t) + E_CAR_mem(t)
f_niche(t)   = max( 0, 1 - L_total_c(t) / L_niche_max )
```

- **Why this term exists:** The body continuously generates fresh naive/reactive T cells from marrow and lymphoid organs (`s_E`), but all circulating T cells - both natural (`E_c`) and engineered CAR-T (`E_CAR_c`, `E_CAR_mem`) - compete for the same limited pool of homeostatic survival cytokines (IL-7 and IL-15), modeled by `L_niche_max`.
- **Why this math form:**
  - *Marrow scaling `W_marrow(t) / W_marrow0`:* Links Step 15a's Friberg myelosuppression directly to immune recovery - when heavy chemo crashes bone marrow, baseline T-cell replacement slows proportionally.
  - *Shared logistic cap `f_niche(t) = max(0, 1 - L_total_c / L_niche_max)`:* Prevents runaway exponential T-cell growth when `Ag_tot` is huge, and automatically creates the exact clinical rationale for **pre-CAR-T lymphodepletion**: depleting `E_c` drops `L_total_c`, pushing `f_niche` close to `1` so infused CAR-T cells in Step 19b expand dramatically. When no CAR-T is given (`E_CAR_c = E_CAR_mem = 0`), `f_niche` collapses cleanly to `max(0, 1 - E_c / L_niche_max)`.
- **Edge case:** If a large IV CAR-T bolus temporarily pushes `L_total_c > L_niche_max`, `max(0, ...)` clamps `f_niche = 0` cleanly so expansion pauses instead of turning negative.

##### Part B - Immunotherapy-Modulated Antigen Priming (`rho_prime_eff`)

```text
rho_prime_eff(t) = rho_prime_0 * ( 1 + g_CTLA4 * h_CTLA4(t, c) + g_IL2_c * h_IL2(t, c) )
                   * ( 1 - eta_dex_T * h_dex(t, c) )
                   + rho_prime_eff(t) * E_c(t) * ( Ag_tot(t) / (K_ag + Ag_tot(t)) ) * f_niche(t)
```

- **Why this term exists:** Anti-CTLA-4 removes the early lymph-node priming brake (`g_CTLA4`), systemic IL-2 fuels T-cell proliferation (`g_IL2_c`), and rescue corticosteroids (`dex`, used for irAEs or CRS) suppress T-cell expansion (`eta_dex_T`).
- **Why this math form:** Separating the immune enhancers `(1 + g_CTLA4 * h_CTLA4 + g_IL2_c * h_IL2)` from the steroid brake `(1 - eta_dex_T * h_dex)` keeps priming non-negative while letting steroids suppress both baseline and immunotherapy-boosted expansion. Multiplying by `Ag_tot / (K_ag + Ag_tot)` guarantees T-cell division saturates smoothly even after massive tumor lysis (e.g., cryoablation) and shuts off cleanly when no antigen is present (`Ag_tot = 0`).
- **Edge case:** With zero drugs (`h_CTLA4 = h_IL2 = h_dex = 0`), `rho_prime_eff = rho_prime_0` (natural baseline priming rate).

##### Part C - Turnover, Chemo Lymphodepletion, and Tumor Trafficking Conservation

```text
- ( d_E0 + d_E_chemo(C_vec(t, c)) ) * E_c(t)
- Sum over i in Set_grid_active(t) of Influx_T_i(t)
+ Sum over i in Set_grid_active(t) of Efflux_T_i(t)
```

- **Why this term exists:** Cytotoxic chemotherapy kills dividing and circulating lymphocytes (`d_E_chemo`), and every T cell entering a tumor box (`Influx_T_i`) leaves the blood while every T cell exiting (`Efflux_T_i`) returns to the blood.
- **Why this math form:** Writing `- (d_E0 + d_E_chemo) * E_c` guarantees `E_c >= 0` strictly and includes optional 2-way chemo synergy/antagonism (`max(0, ...)`). Including `- Sum Influx_T_i + Sum Efflux_T_i` conserves total T-cell count strictly between blood and 3D tissue (though when the tumor is tiny compared to the whole-body lymphoid pool, dropping those two sums gives the standard large-reservoir simplification).
- **Edge case:** In healthy drug-free, tumor-free homeostasis (`Ag_tot = 0`, `Influx = Efflux = 0`, `W_marrow = W_marrow0`, `d_E_chemo = 0`), `E_c` settles cleanly to baseline steady state `E_c0 = s_E / d_E0`.

**How the parts interact:** `dE_c / dt` captures the central clinical balancing act of chemo-immunotherapy: chemotherapy generates tumor antigens (`Ag_tot`) that *fuel* Part B, yet simultaneously depletes `E_c` via `d_E_chemo` and slows `s_E` via `W_marrow` - meaning drug timing and dose dictate whether chemo helps or sabotages the patient's immune response.

**Symbol Intuition Table (Shared Across Equation 18.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `s_E` | A | Baseline naive/reactive T-cell production rate from marrow and lymphoid organs | Higher values raise steady-state `E_c0 = s_E / d_E0`; if `0`, no baseline replenishment occurs |
| `W_marrow / W_marrow0` | A | Normalized bone-marrow health ratio from Friberg myelosuppression (Step 15a) | Near `1` sustains normal production; drops toward `0` during chemo-induced myelosuppression, slowing `E_c` recovery |
| `L_niche_max` | A | Shared systemic lymphoid carrying capacity (`E_c + E_CAR_c + E_CAR_mem`) | Higher ceiling permits larger total circulating T- and CAR-T-cell peaks before homeostatic growth saturates |
| `f_niche(t)` | A, B | Shared homeostatic niche factor (`max(0, 1 - L_total_c / L_niche_max)`) | Drops to `0` when circulating space is full; rises toward `1` after lymphodepletion, strongly boosting CAR-T/T-cell expansion |
| `rho_prime_0` | B | Baseline antigen-driven systemic T-cell expansion rate | Higher values produce a faster, stronger systemic T-cell surge after tumor death; if `0`, antigen priming shuts off |
| `K_ag` | B | Half-maximal antigen presentation rate needed for 50% priming speed | Lower `K_ag` triggers strong priming even from small death bursts; higher `K_ag` requires heavy lysis or vaccines |
| `g_CTLA4` | B | Systemic anti-CTLA-4 priming expansion boost | Directly amplifies `rho_prime_eff` (while also driving systemic irAEs in Step 15b); `0` removes CTLA-4 priming boost |
| `g_IL2_c` | B | Systemic IL-2 priming expansion boost | Directly amplifies `rho_prime_eff` (while also driving systemic CRS in Step 16); `0` removes IL-2 priming boost |
| `eta_dex_T` | B | Corticosteroid (`dex`) suppression of T-cell proliferation (`[0, 1]`) | Captures the clinical trade-off of giving steroids for irAEs/CRS (calms toxicity, slows T-cell growth); `0` ignores steroids |
| `d_E0` | C | Natural systemic T-cell turnover / death rate | Higher values lower baseline `E_c0 = s_E / d_E0` and shorten post-priming T-cell persistence |
| `d_E_chemo` | C | Chemotherapy-induced lymphodepletion kill rate on T cells | Higher values deplete `E_c` during chemo cycles (can open `f_niche` before CAR-T, or hurt concurrent ICI); `0` for non-lymphotoxic drugs |

---

#### Equation 18.3: Local Blood-to-Box Trafficking and Neighbor Chemotaxis (`Influx_T_i`, `Efflux_T_i`, `T_nbr_flux`)

**Master equations:**

```text
Blood-to-tissue entry and return:
  Influx_T_i(t) = k_inf_i * V_geom_i * exp( -c_ecm_T * phi_ecm_i(t) ) * ( 1 + eta_T * h_lysis(t, i) ) * E_c(t)
  Efflux_T_i(t) = k_eff_i * E_iA(t)

Optional conservative neighbor-to-neighbor T-cell crawling & chemotaxis:
  J_TA_i_to_j(t)   = D_T * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) )
                   * exp( chi_T * ( h_lysis(t, j) - h_lysis(t, i) ) ) * ( E_iA(t) / V_geom_i )
  J_TX_i_to_j(t)   = D_TX * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) ) * ( E_iX(t) / V_geom_i )

  T_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_TA_j_to_i(t) - J_TA_i_to_j(t) )
  T_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_TX_j_to_i(t) - J_TX_i_to_j(t) )
```

**High-level structure:** T cells enter each 3D box from blood vessels blocked by thick collagen and lured in by lysis alarms (Part A), and can also crawl between adjacent boxes toward neighboring lysis hotspots while strictly conserving cell counts across every shared face (Part B).

##### Part A - Perfusion-, ECM-, and Chemokine-Gated Blood Infiltration (`Influx_T_i`, `Efflux_T_i`)

```text
Influx_T_i(t) = k_inf_i * V_geom_i * exp( -c_ecm_T * phi_ecm_i(t) ) * ( 1 + eta_T * h_lysis(t, i) ) * E_c(t)
Efflux_T_i(t) = k_eff_i * E_iA(t)
```

- **Why this term exists:** Even when a patient has millions of tumor-reactive T cells in their blood (`E_c`), solid tumors often stay "immune-excluded" because dense collagen stroma wraps around the tumor and blocks T cells from crossing out of blood vessels, whereas inflammatory DAMP/lysis signals (`h_lysis`) activate vessel walls and pull T cells inside.
- **Why this math form:**
  - *`k_inf_i * V_geom_i` (intensive perfusion rate times box volume):* High in well-perfused `Set_Nc`, near `0` in hypoxic `Set_Np`. Scaling by `V_geom_i` keeps infiltration per unit volume strictly invariant when boxes split or merge in Step 14.
  - *`exp(-c_ecm_T * phi_ecm_i)`:* Exponentially suppresses T-cell entry in dense fibrotic stroma while staying strictly positive; when MMP enzymes digest collagen (Eq. 11.3), `phi_ecm_i` drops and T-cell entry opens up.
  - *`1 + eta_T * h_lysis(t, i)`:* Baseline immune patrol (`1`) gets boosted up to `(1 + eta_T)`-fold when dying tumor cells or senescent SASP cells emit `h_lysis` alarms (Step 17c).
- **Edge case:** Setting `k_eff_i = 0` models complete local T-cell retention once extravasated; inside an avascular necrotic core (`k_inf_i = 0`), T cells can only arrive by crawling in from well-perfused rim neighbors via Part B.

##### Part B - Conservative Finite-Volume Inter-Box T-Cell Migration (`J_TA_i_to_j`, `T_nbr_flux`)

```text
J_TA_i_to_j(t)   = D_T * ( Area_ij / d_ij ) * exp( -c_ecm_T * phi_ecm_ij(t) )
                 * exp( chi_T * ( h_lysis(t, j) - h_lysis(t, i) ) ) * ( E_iA(t) / V_geom_i )
T_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_TA_j_to_i(t) - J_TA_i_to_j(t) )
```

- **Why this term exists:** Because poorly perfused interior boxes (`Set_Np`) have almost no direct vascular entry (`k_inf_i ~ 0`), active T cells that exit blood vessels at the outer tumor rim (`Set_Nc`) must crawl inward across box faces to reach hypoxic interior cancer cells.
- **Why this math form:**
  - *Density-driven finite-volume flux `(Area_ij / d_ij) * (E_iA / V_geom_i)`:* Using concentration `E_iA / V_geom_i` ensures that when two unequal-sized octree boxes sit at equal T-cell density (`E_iA / V_geom_i = E_jA / V_geom_j`) with flat `h_lysis`, forward and reverse fluxes cancel identically (`J_TA_i_to_j = J_TA_j_to_i`).
  - *Upwind non-negativity & face conservation:* Because `J_TA_i_to_j >= 0` depends strictly on source box `i`'s density (`E_iA / V_geom_i`), box `i` can never be driven negative, and subtracting `J_TA_i_to_j` from `i` while adding the exact same term to `j` conserves total T-cell count across the entire 3D grid identically.
  - *Active vs. exhausted motility:* Exhausted T cells (`E_iX`) use slower undirected diffusion (`D_TX <= D_T`, no chemotaxis `chi_T`), reflecting their sluggish, dysfunctional state.
- **Edge case:** Setting `D_T = D_TX = 0` disables inter-box T-cell crawling cleanly if blood infiltration dominates.

**How the parts interact:** Parts A and B naturally reproduce all three classical tumor immune phenotypes: **immune-desert** (low `E_c` or `Ag_tot`), **immune-excluded** (high `E_c`, but high `c_ecm_T * phi_ecm_i` traps T cells at the rim), and **immune-inflamed** (low ECM + high `h_lysis` draws T cells deep into the tumor).

**Symbol Intuition Table (Shared Across Equation 18.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `k_inf_i` | A | Vascular T-cell extravasation rate per unit box volume | High in well-perfused `Set_Nc`, near `0` in `Set_Np`; `0` blocks direct blood entry into box `i` |
| `k_eff_i` | A | Local active T-cell exit rate back into the bloodstream | Higher values drain T cells out of tissue faster; `0` locks infiltrated T cells inside tissue |
| `c_ecm_T` | A, B | Physical collagen/ECM barrier strength blocking T-cell entry and crawling | High values create an "immune-excluded" tumor rim; `0` lets T cells pass freely through ECM |
| `eta_T` | A | Lysis/DAMP fold-boost to vascular T-cell recruitment | Higher values pull more blood T cells into dying/necrotic boxes; `0` leaves baseline extravasation flat |
| `chi_T` | B | Inter-box chemotactic steering sensitivity of active T cells toward `h_lysis` | Higher values steer crawling T cells strongly up lysis gradients; `0` gives undirected diffusion |
| `D_T` | B | Tissue crawling diffusivity of active endogenous T cells (`E_iA`) | Higher values let rim-infiltrating active T cells penetrate deeper into poorly perfused `Set_Np` cores; `0` disables active crawling |
| `D_TX` | B | Tissue crawling diffusivity of exhausted endogenous T cells (`E_iX`) | Typically `<= D_T` (sluggish movement); `0` keeps exhausted T cells stationary inside their box |

---

#### Equation 18.4: Local T-Cell Exhaustion, Reinvigoration, IL-2 Expansion, and Voxel ODEs (`mu_exh_i`, `mu_rec_i`, `Prolif_T_i`, `dE_iA / dt`, `dE_iX / dt`)

**Master equations:**

```text
phi_evade_i(t) = [ Sum over clone in Set_clones of ( p_evade(clone) * N_i,clone(t) ) ]
                 / ( N_cancer_i(t) + eps_T * V_geom_i )

mu_exh_i(t)    = ( mu_exh_0 + mu_tumor_exh * phi_evade_i(t)
                   * ( 1 - eta_PD1 * h_PD1(t, i) ) * ( 1 - eta_CTLA4_loc * h_CTLA4(t, i) ) )
               * ( 1 + c_hyp_exh * ( 1 - h_O2(t, i) ) + c_acid_exh * h_add_acid(t, i) )

mu_rec_i(t)    = mu_rec_0 * ( 1 + g_rec_PD1 * h_PD1(t, i) + g_rec_IL2 * h_IL2(t, i) )

Prolif_T_i(t)  = rho_T_loc * h_IL2(t, i) * phi_crowd_imm_i(t) * ( 1 - eta_dex_T * h_dex(t, i) ) * E_iA(t)

dE_iA / dt = Influx_T_i(t) - Efflux_T_i(t) + Prolif_T_i(t)
           - mu_exh_i(t) * E_iA(t) + mu_rec_i(t) * E_iX(t)
           - ( d_E_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iA(t)
           + T_nbr_flux_iA(t)

dE_iX / dt = mu_exh_i(t) * E_iA(t) - mu_rec_i(t) * E_iX(t)
           - ( d_EX_loc0 + d_E_chemo(C_vec_i(t)) ) * E_iX(t)
           + T_nbr_flux_iX(t)
```

**High-level structure:** Inside every 3D box, active hunter T cells (`E_iA`) fight a local tug-of-war: tumor checkpoints, hypoxia, and metabolic acid push them into a tired exhausted pool (`E_iX`, Part A), while checkpoint inhibitors and local IL-2 revive exhausted cells and expand active fighters (Part B), all balanced inside two coupled non-negative voxel ODEs (Part C).

##### Part A - Tumor Checkpoint Evasion & Metabolic Exhaustion (`phi_evade_i`, `mu_exh_i`)

```text
phi_evade_i(t) = [ Sum over clone in Set_clones of ( p_evade(clone) * N_i,clone(t) ) ]
                 / ( N_cancer_i(t) + eps_T * V_geom_i )

mu_exh_i(t)    = ( mu_exh_0 + mu_tumor_exh * phi_evade_i(t)
                   * ( 1 - eta_PD1 * h_PD1(t, i) ) * ( 1 - eta_CTLA4_loc * h_CTLA4(t, i) ) )
               * ( 1 + c_hyp_exh * ( 1 - h_O2(t, i) ) + c_acid_exh * h_add_acid(t, i) )
```

- **Why this term exists:** In real solid tumors, T cells frequently sit right next to cancer cells and still fail to kill them because (1) cancer clones express PD-L1 and recruit suppressive Tregs (`phi_evade_i`), and (2) oxygen-starved acidic cores metabolically burn out T cells.
- **Why this math form:**
  - *Scale-invariant clone-weighted evasion `phi_evade_i in [0, 1]`:* Averages each clone's checkpoint strength `p_evade(clone)` across the live cancer mix in box `i`, with scale-invariant density floor `eps_T * V_geom_i` preventing `0 / 0` in empty boxes while keeping `phi_evade_i` invariant under octree splits and merges.
  - *Multiplicative checkpoint blockade `(1 - eta_PD1 * h_PD1) * (1 - eta_CTLA4_loc * h_CTLA4)`:* Local anti-PD-1 blocks PD-L1 exhaustion while local anti-CTLA-4 relieves intratumoral Treg suppression (especially potent under direct intratumoral injection in Step 10); multiplying both factors keeps tumor-driven exhaustion strictly non-negative.
  - *Metabolic stress multiplier `(1 + c_hyp_exh * (1 - h_O2) + c_acid_exh * h_add_acid)`:* Hypoxia and excess acidosis multiply *both* baseline and tumor-driven exhaustion - crucially using centered `h_add_acid = max(0, h_acid - h_ref_acid)` from Step 7a so normal arterial pH produces zero artificial T-cell exhaustion.
- **Edge case:** Even with `100%` PD-1 blockade (`eta_PD1 * h_PD1 = 1`), a deeply hypoxic, acidic core (`1 - h_O2 -> 1`, `h_add_acid -> 1`) still drives elevated `mu_exh_0 * (1 + c_hyp_exh + c_acid_exh)` - explaining why checkpoint drugs alone often fail in hypoxic solid cores.

##### Part B - Reinvigoration (`mu_rec_i`) and Local IL-2 Proliferation (`Prolif_T_i`)

```text
mu_rec_i(t)   = mu_rec_0 * ( 1 + g_rec_PD1 * h_PD1(t, i) + g_rec_IL2 * h_IL2(t, i) )
Prolif_T_i(t) = rho_T_loc * h_IL2(t, i) * phi_crowd_imm_i(t) * ( 1 - eta_dex_T * h_dex(t, i) ) * E_iA(t)
```

- **Why this term exists:** Anti-PD-1 and IL-2 do not just prevent *new* exhaustion - they partially wake up already-exhausted T cells (`E_iX -> E_iA`), and local IL-2 (especially injected intratumorally) stimulates active T cells to divide right inside the tumor.
- **Why this math form:** Scaling `mu_rec_0` by `(1 + g_rec_PD1 * h_PD1 + g_rec_IL2 * h_IL2)` keeps recovery strictly non-negative and lets both agents synergize cleanly. Multiplying `Prolif_T_i` by Step 12's crowding throttle `phi_crowd_imm_i(t)` prevents dividing T cells from infinitely overstuffing a box, while `(1 - eta_dex_T * h_dex)` models local steroid suppression.
- **Edge case:** Without local IL-2 (`h_IL2 = 0`), `Prolif_T_i = 0` (local proliferation relies purely on systemic priming `E_c` + infiltration); if `mu_rec_0 = 0`, exhaustion becomes strictly irreversible.

##### Part C - Coupled Active (`E_iA`) and Exhausted (`E_iX`) Voxel ODEs

```text
dE_iA / dt = Influx_T_i - Efflux_T_i + Prolif_T_i - mu_exh_i * E_iA + mu_rec_i * E_iX - (d_E_loc0 + d_E_chemo) * E_iA + T_nbr_flux_iA
dE_iX / dt = mu_exh_i * E_iA - mu_rec_i * E_iX - (d_EX_loc0 + d_E_chemo) * E_iX + T_nbr_flux_iX
```

- **Why this term exists:** Keeping `E_iA` and `E_iX` as two separate pools lets exhausted T cells physically remain inside the tumor (still taking up space in `VolCell_i`, Step 11.1) without killing cancer cells, while remaining available as a reserve that anti-PD-1 can rapidly wake back up.
- **Why this math form:** Every exhaustion loss `-mu_exh_i * E_iA` enters `dE_iX / dt` identically as `+mu_exh_i * E_iA` (and vice versa for `mu_rec_i * E_iX`), strictly conserving local T cells during state switching. Both pools suffer local chemotherapy killing `d_E_chemo(C_vec_i(t))`, which is evaluated at *local* box concentrations (so poorly perfused cores spare local T cells slightly more than well-perfused rims).
- **Edge case:** Because every negative term in `dE_iA / dt` multiplies `E_iA` (and every negative term in `dE_iX / dt` multiplies `E_iX`), both pools stay strictly `>= 0` for all time.

**How the parts interact:** In an untreated tumor, T cells enter `E_iA`, quickly burn out via `mu_exh_i` into `E_iX`, and sit helplessly while the tumor grows. Delivering anti-PD-1 hits this switch from *both* sides simultaneously - slashing `mu_exh_i` while boosting `mu_rec_i` - converting dormant `E_iX` back into active killers `E_iA` right inside the tumor.

**Symbol Intuition Table (Shared Across Equation 18.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `p_evade(clone)` | A | Immune-evasion / checkpoint expression strength of cancer clone (`[0, 1]`) | Higher values raise `phi_evade_i`, accelerating exhaustion and shielding that clone from killing (Eq. 18.5); `0` removes checkpoint evasion for that clone |
| `phi_evade_i` | A | Cancer-weighted average checkpoint evasion inside box `i` (`[0, 1]`) | Higher values drive stronger tumor-induced T-cell exhaustion via `mu_tumor_exh`; `0` in cancer-free or non-evading boxes |
| `eps_T` | A | Tiny scale-invariant cell-density floor (`cells / volume`) | Prevents `0 / 0` when `N_cancer_i = 0` while keeping `phi_evade_i` invariant under octree splits/merges |
| `mu_exh_0` | A | Baseline spontaneous tissue exhaustion rate of active T cells (`1 / time`) | Higher values drain `E_iA` into `E_iX` even without tumor checkpoints; `0` means exhaustion is purely tumor-driven |
| `mu_tumor_exh` | A | Maximum tumor-checkpoint-driven T-cell exhaustion rate (`1 / time`) | Higher values accelerate burnout of `E_iA` in checkpoint-rich boxes; `0` decouples exhaustion from `phi_evade_i` |
| `eta_PD1` | A | Local anti-PD-1 checkpoint blockade efficiency on T cells (`[0, 1]`) | Closer to `1` means local `h_PD1` strongly blocks tumor-driven exhaustion (and strips the killing shield in Eq. 18.5); `0` disables anti-PD-1 blockade |
| `eta_CTLA4_loc` | A | Local anti-CTLA-4 suppression-relief efficiency inside box `i` (`[0, 1]`) | Closer to `1` means local `h_CTLA4` strongly relieves intratumoral checkpoint/Treg exhaustion; `0` limits anti-CTLA-4 to systemic priming |
| `c_hyp_exh` | A | Exhaustion amplification factor from local hypoxia (`1 - h_O2`) | Larger values make hypoxic `Set_Np` cores hostile immune sanctuaries even during anti-PD-1 therapy; `0` ignores oxygen loss |
| `c_acid_exh` | A | Exhaustion amplification factor from excess metabolic acidity (`h_add_acid`) | Larger values accelerate T-cell burnout in acidic cores above normal blood pH; `0` ignores acidosis |
| `mu_rec_0` | B | Baseline natural exhaustion recovery rate (`E_iX -> E_iA`, `1 / time`) | Higher values convert dormant `E_iX` back into active killers faster; `0` makes T-cell exhaustion strictly irreversible |
| `g_rec_PD1` | B | Local anti-PD-1 fold-boost to T-cell exhaustion recovery | Higher values make anti-PD-1 rapidly reinvigorate dormant `E_iX` cells; `0` means anti-PD-1 only blocks new exhaustion |
| `g_rec_IL2` | B | Local IL-2 fold-boost to T-cell exhaustion recovery | Higher values let local IL-2 wake exhausted `E_iX` back into `E_iA`; `0` decouples recovery from IL-2 |
| `rho_T_loc` | B | Maximum local IL-2-driven proliferation rate of active T cells (`1 / time`) | Higher values drive a stronger local T-cell burst under intratumoral/systemic IL-2; `0` disables local T-cell division |
| `phi_crowd_imm_i` | B | Mechanical crowding throttle for local immune proliferation (Step 12, `[0, 1]`) | Drops toward `0` as box `i` approaches `phi_max_i`, stopping dividing T cells from overstuffing the box |

---

#### Equation 18.5: Ratio-Dependent Endogenous T-Cell Killing Hazard (`r_imm_i`, `h_imm`, `haz_death_Tcell_i`)

```text
r_imm_i(t) = E_iA(t) / ( N_cancer_i(t) + eps_T * V_geom_i )
h_imm(t, i) = ( r_imm_i(t)^p_imm ) / ( r_imm_i(t)^p_imm + r50_imm^p_imm )

haz_death_Tcell_i(s, t) = A_imm * alpha_imm(clone(s))
                        * ( 1 - b_evade * p_evade(clone(s)) * ( 1 - eta_PD1 * h_PD1(t, i) ) )
                        * h_imm(t, i)
```

**Core idea:** One T cell cannot simultaneously kill a thousand cancer cells at full speed - killing depends on the local **effector-to-target ratio** (`r_imm_i`), then scales per cancer clone by how visible that clone is (`alpha_imm`) and how strongly its checkpoints shield it (`p_evade`), before adding straight into Step 7's Stage 1 death hazard.

**Why it is shaped this way:**
- **Effector-to-target ratio `r_imm_i = E_iA / (N_cancer_i + eps_T * V_geom_i)` (not raw `E_iA`):** If you used raw `E_iA` (mass action), `100` T cells would kill a single cancer cell and `1,000,000` cancer cells at the same per-cell hazard rate - implying each T cell could kill thousands of cells per hour. Dividing by `N_cancer_i` captures **handling-time saturation** (killer cells get swamped by huge tumor loads and become much more lethal per cancer cell as the tumor shrinks - a key reason debulking chemo/surgery/radiation helps immunotherapy finish off residual disease). Using `eps_T * V_geom_i` keeps `r_imm_i` strictly finite and **octree scale-invariant**.
- **Saturating Hill kill curve `h_imm(t, i) in [0, 1]`:** Even when T cells vastly outnumber cancer cells (`r_imm_i >> r50_imm`), cytotoxic lysis takes finite physical contact time, so killing hazard caps smoothly at `A_imm` rather than exploding to infinity.
- **Clone-specific visibility `alpha_imm` and anti-PD-1-releasable shield `(1 - b_evade * p_evade * (1 - eta_PD1 * h_PD1))`:**
  - *Self-tolerance:* Setting `alpha_imm = 0` for all resident healthy states `Set_healthy` guarantees `haz_death_Tcell_i = 0` on normal margin cells automatically.
  - *Immunoediting:* Inside the exact same box sharing the exact same `h_imm(t, i)`, highly antigenic low-evasion clones die rapidly while clones that mutate to lower `alpha_imm` or higher `p_evade` survive and take over.
  - *Direct PD-1 disinhibition:* Even before anti-PD-1 revives exhausted `E_iX` cells, `1 - eta_PD1 * h_PD1` immediately strips away the `p_evade` killing shield on already-active `E_iA` cells.

**Extreme-case checks:**
- *No active T cells (`E_iA = 0`):* `r_imm_i = 0 -> h_imm = 0 -> haz_death_Tcell_i = 0`, and by Step 7e's death-mode coupling, `Prob2_i(immune_lysis | s, death) = 0` strictly.
- *Huge tumor overload (`N_cancer_i >> E_iA / r50_imm`):* `r_imm_i << r50_imm`, so `h_imm -> 0` - T cells are numerically overwhelmed until chemo, radiation, or surgery debulks `N_cancer_i`.
- *Minimal residual disease (`N_cancer_i` tiny, `E_iA` strong):* `r_imm_i >> r50_imm`, pushing `h_imm -> 1` so surviving antigen-positive cancer cells face peak killing rate `A_imm * alpha_imm`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `r_imm_i(t)` | Local active T-cell to cancer-cell ratio (`E_iA / (N_cancer_i + eps_T * V_geom_i)`) | Rises as `E_iA` grows OR as therapy debulks `N_cancer_i`; strictly invariant under octree splits/merges |
| `r50_imm` | Effector-to-target ratio needed for 50% of maximum T-cell killing speed | Smaller `r50_imm` means fewer T cells per cancer cell are needed for strong killing; larger `r50_imm` requires denser T-cell infiltration |
| `p_imm` | Hill steepness exponent of the ratio-dependent T-cell killing curve | Higher `p_imm` turns killing into a sharper on/off threshold around `r50_imm`; `1` gives a smooth Michaelis-Menten curve |
| `A_imm` | Maximum per-cell immune killing hazard rate (`1 / time`) | Directly scales peak killing speed when T cells outnumber targets; `0` turns off endogenous T-cell killing |
| `alpha_imm(clone(s))` | Clone antigenicity / visibility to endogenous T cells | Higher values increase selective killing of clone `s`; `0` for `Set_healthy` (self-tolerance) and antigen-loss escape clones |
| `b_evade` | Maximum killing-shield strength (`[0, 1]`) conferred by tumor checkpoints | Closer to `1` allows strongly evasive clones to block nearly all active T-cell lysis unless anti-PD-1 is present; `0` disables checkpoint shielding of killing |
| `p_evade(clone(s))` | Checkpoint / immune-evasion expression level (`[0, 1]`) of cancer clone `clone(s)` | Higher values shield clone `s` from active `E_iA` killing until local anti-PD-1 (`eta_PD1 * h_PD1`) removes the shield; `0` leaves clone `s` unshielded |

---

### Intuition for Step 19: Engineered CAR-T Cells

*[<- Back to Step 19 Equations](#step-19-engineered-car-t-cells)*

---

#### Equation 19.1: Clonal CAR Target Burden, Antigen Escape, and Split IV vs. Intratumoral Delivery

**Master equations:**

```text
Dual-target / tandem CAR-T antigen expression (optional):
  alpha_CAR = 1 - ( 1 - alpha_CAR1 ) * ( 1 - alpha_CAR2 )

Local and global CAR-target cancer burden:
  N_CAR_pos_i(t) = Sum over s in Set_cancer of [ alpha_CAR(clone(s)) * N_i,s(t) ]
  Ag_CAR_tot(t)  = Sum over i in Set_grid_active(t) of N_CAR_pos_i(t)

Split delivery (IV infusion + direct intratumoral injection, with w_CAR_i >= 0, Sum over i of w_CAR_i = 1):
  R_CAR(t)       = R_CAR_sys(t) + Sum over i in Set_grid_active(t) of R_CAR_inj(t, i)
  R_CAR_inj(t,i) = w_CAR_i * R_CAR_loc(t)

Instantaneous boluses at time t0:
  IV bolus:            E_CAR_c(t0+)  = E_CAR_c(t0-)  + Dose_CAR_sys
  Intratumoral bolus:  E_CAR_iA(t0+) = E_CAR_iA(t0-) + w_CAR_i * Dose_CAR_loc
```

**High-level structure:** Measure how much recognizable CAR target sits inside each box and across the whole tumor (Part A), then allow living CAR-T cells to enter either through the bloodstream or straight into targeted 3D tumor boxes with exact cell conservation (Part B).

##### Part A - Target Expression, Dual-Target Coverage, and Antigen Burden (`alpha_CAR`, `N_CAR_pos_i`, `Ag_CAR_tot`)

```text
alpha_CAR      = 1 - ( 1 - alpha_CAR1 ) * ( 1 - alpha_CAR2 )   (for dual-target / tandem CAR-T)
N_CAR_pos_i(t) = Sum over s in Set_cancer of [ alpha_CAR(clone(s)) * N_i,s(t) ]
Ag_CAR_tot(t)  = Sum over i in Set_grid_active(t) of N_CAR_pos_i(t)
```

- **Why this term exists:** Engineered CAR-T cells only recognize the specific surface marker(s) built into their receptor (`alpha_CAR`), completely separate from the natural MHC antigens (`alpha_imm`) hunted by endogenous T cells in Step 18. Tracking `alpha_CAR` per clone lets CAR-negative mutants survive and cause clinical **antigen-negative relapse**.
- **Why this math form:**
  - *Dual-target OR-gate `1 - (1 - alpha_CAR1) * (1 - alpha_CAR2)`:* Represents probabilistic union across two targets. If a clone expresses *either* Antigen 1 or Antigen 2 at `1`, `alpha_CAR = 1` - meaning the tumor must lose *both* targets simultaneously to escape (`alpha_CAR1 = alpha_CAR2 = 0`).
  - *Antigen-weighted counts `N_CAR_pos_i` and `Ag_CAR_tot`:* Weighting each cancer state by `alpha_CAR(clone(s)) in [0, 1]` means dimly expressing clones stimulate less CAR-T proliferation (Eq. 19.4), less CRS (Eq. 16.1), and less memory reactivation (Eq. 19.2) than brightly expressing clones, while keeping counts strictly extensive across octree splits and merges.
- **Edge case:** If all surviving cancer clones mutate to `alpha_CAR = 0`, `N_CAR_pos_i = Ag_CAR_tot = 0` - shutting down CAR-T killing, local CAR-T proliferation, and tumor-driven CRS simultaneously.

##### Part B - Split IV vs. Direct Intratumoral Administration (`R_CAR`, `w_CAR_i`, Boluses)

```text
R_CAR(t)       = R_CAR_sys(t) + Sum over i in Set_grid_active(t) of R_CAR_inj(t, i)
R_CAR_inj(t,i) = w_CAR_i * R_CAR_loc(t)       (with Sum over i of w_CAR_i = 1)
```

- **Why this term exists:** In solid carcinomas, IV-infused CAR-T cells (`R_CAR_sys`, `Dose_CAR_sys`) often get trapped in the lungs, cause off-tumor organ damage (`Step 15b`), or bounce off high tumor fluid pressure and dense collagen (`f_bar_i` in Eq. 19.3). Direct intratumoral / locoregional injection (`R_CAR_inj`, `Dose_CAR_loc`) places active CAR-T cells directly inside the tumor core, bypassing vascular entry barriers completely.
- **Why this math form:** Normalizing the spatial needle-depot weights (`Sum w_CAR_i = 1`, conserved under Step 14 split/merge) guarantees total delivered living cells equal `R_CAR_loc` (or `Dose_CAR_loc`) identically. Adding the injection's liquid carrier medium into `Q_inj_i(t)` (Eq. 13.3) transiently raises local `P_fluid_i`, which physically helps push injected CAR-T cells outward from the needle depot via `rf_CAR * Q_fl_i_to_j` (Eq. 19.3).
- **Edge case:** Setting `R_CAR_loc = Dose_CAR_loc = 0` recovers standard IV CAR-T therapy; setting `R_CAR_sys = Dose_CAR_sys = 0` models pure intratumoral CAR-T therapy (from which cells can still gradually spill into `E_CAR_c` via `Efflux_CAR_i`).

**How the parts interact:** Part A defines what the CAR-T cells can "see" in every voxel, while Part B gives the schedule optimizer full control over *where* living CAR-T cells start - letting it compare IV infusion, split dosing, and multi-site intratumoral injection head-to-head against Step 15b off-tumor damage and Step 16 CRS caps.

**Symbol Intuition Table (Shared Across Equation 19.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `alpha_CAR(s)` | A | CAR target antigen level (`[0, 1]`) on clone `s` or healthy `lineage` | `1` = full target recognition; `0` = complete CAR-T escape (or healthy tissue sparing) |
| `N_CAR_pos_i(t)` | A | Local voxel antigen-weighted cancer cell burden | Drives local CAR-T proliferation, antigen exhaustion, and CRS engagement; `0` shuts off local CAR-T activation |
| `Ag_CAR_tot(t)` | A | Global whole-tumor antigen-weighted cancer burden | Drives systemic central-memory CAR-T reactivation (`E_CAR_mem -> E_CAR_c`); `0` keeps memory dormant |
| `R_CAR_sys` | B | Continuous IV CAR-T infusion rate into blood pool `E_CAR_c` | Steadily raises circulating `E_CAR_c` (subject to `f_bar_i` entry barrier and off-tumor risk); `0` for intratumoral-only delivery |
| `Dose_CAR_sys` | B | Instantaneous IV CAR-T bolus dose into blood pool `E_CAR_c` at `t0` | Immediately spikes circulating `E_CAR_c` (higher acute off-tumor/CRS risk); `0` if unused |
| `R_CAR_loc` | B | Total continuous intratumoral CAR-T injection rate across depot boxes | Steadily feeds active `E_CAR_iA` directly inside the tumor, bypassing `f_bar_i` and lowering initial blood `E_CAR_c`; `0` for IV-only delivery |
| `Dose_CAR_loc` | B | Total instantaneous intratumoral CAR-T bolus dose at `t0` | Immediately spikes active `E_CAR_iA` in depot boxes (with carrier liquid entering `Q_inj_i`), bypassing vascular barriers; `0` if unused |
| `w_CAR_i` | B | Normalized spatial depot weight for box `i` (`>= 0`, `Sum_i w_CAR_i = 1`) | Concentrating weight on fewer boxes creates a denser local CAR-T peak; `0` places box `i` outside the needle depot |

---

#### Equation 19.2: Systemic Circulating CAR-T Effector (`E_CAR_c`) and Central Memory (`E_CAR_mem`) ODEs

**Master equations:**

```text
d_CAR_chemo(C_vec(t, comp)) = max( 0, Sum Add_CAR_q * h_CAR_q + Sum over q < r of Add_CAR_int_q,r * h_CAR_q * h_CAR_r )
d_mem_chemo(C_vec(t, c))    = max( 0, Sum Add_mem_q * h_mem_q + Sum over q < r of Add_mem_int_q,r * h_mem_q * h_mem_r )

dE_CAR_c / dt = R_CAR_sys(t)
              + r_homeo_CAR * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_c(t)
              + r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
              - k_to_mem * E_CAR_c(t)
              - ( d_CAR_c0 + d_CAR_chemo(C_vec(t, c)) ) * E_CAR_c(t)
              - Sum over i in Set_grid_active(t) of Influx_CAR_i(t)
              + Sum over i in Set_grid_active(t) of Efflux_CAR_i(t)

dE_CAR_mem / dt = k_to_mem * E_CAR_c(t)
                + r_homeo_mem * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_mem(t)
                - r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
                - ( d_mem_0 + d_mem_chemo(C_vec(t, c)) ) * E_CAR_mem(t)
```

**High-level structure:** Circulating CAR-T cells expand inside the same homeostatic blood cytokine space as natural T cells (Part A), bank long-lived central memory cells that wake back up if the tumor relapses (Part B), and lose cells to natural turnover, chemotherapy, or extravasation into tumor boxes (Part C).

##### Part A - Shared Lymphoid Homeostatic Expansion and Steroid Suppression (`f_niche`, `eta_dex_CAR`)

```text
+ r_homeo_CAR * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_c(t)
+ r_homeo_mem * f_niche(t) * ( 1 - eta_dex_CAR * h_dex(t, c) ) * E_CAR_mem(t)
```

- **Why this term exists:** Clinically, infusing CAR-T cells without prior lymphodepleting chemotherapy (like fludarabine/cyclophosphamide) leads to poor CAR-T engraftment because the patient's existing lymphocytes soak up all homeostatic IL-7 and IL-15 cytokines. Conversely, giving steroids (`dex`) to calm severe CRS or ICANS slows CAR-T expansion.
- **Why this math form:** Reusing Step 18's shared niche factor `f_niche(t) = max(0, 1 - (E_c + E_CAR_c + E_CAR_mem) / L_niche_max)` couples endogenous and engineered T cells mechanically: pre-CAR-T chemo slashes `E_c`, opening `f_niche -> 1` so even a modest CAR-T dose multiplies rapidly in blood; once `L_total_c` refills `L_niche_max`, homeostatic growth shuts off cleanly. Multiplying by `(1 - eta_dex_CAR * h_dex)` captures the exact clinical steroid trade-off without ever turning growth negative.
- **Edge case:** Without prior lymphodepletion (`E_c` near `L_niche_max`), `f_niche ~ 0`, starving circulating CAR-T expansion so only intratumoral antigen-driven growth (`Prolif_CAR_i`) can expand them.

##### Part B - Central Memory Formation and Relapse Reactivation (`k_to_mem`, `r_react`)

```text
- k_to_mem * E_CAR_c(t)  +  r_react * E_CAR_mem(t) * ( Ag_CAR_tot(t) / (K_react + Ag_CAR_tot(t)) )
```

- **Why this term exists:** Short-lived effector CAR-T cells (`d_CAR_c0` relatively large) die off weeks after infusion, yet durable remissions depend on a smaller pool of long-lived central memory CAR-T cells (`d_mem_0 << d_CAR_c0`) that patrol quietly for months and surge back into active effectors if residual target-positive cancer cells regrow.
- **Why this math form:** The conversion terms `k_to_mem * E_CAR_c` and `r_react * E_CAR_mem * Ag_CAR_tot / (K_react + Ag_CAR_tot)` appear with exact opposite signs in `dE_CAR_c / dt` and `dE_CAR_mem / dt`, conserving total systemic CAR-T cells during differentiation and reactivation. Saturating reactivation by `Ag_CAR_tot / (K_react + Ag_CAR_tot)` keeps memory quiet when the tumor is gone (`Ag_CAR_tot = 0`) and caps reactivation speed at `r_react` when tumor burden is huge.
- **Edge case:** Setting `k_to_mem = 0` (with `E_CAR_mem(0) = 0`) cleanly reduces the systemic CAR-T layer to a single circulating effector pool `E_CAR_c`.

##### Part C - Chemo Sequencing Sensitivity and Blood-Tumor Conservation (`d_CAR_chemo`, `Influx_CAR_i`, `Efflux_CAR_i`)

```text
- ( d_CAR_c0 + d_CAR_chemo(C_vec(t, c)) ) * E_CAR_c(t)
- Sum over i of Influx_CAR_i(t) + Sum over i of Efflux_CAR_i(t)
```

- **Why this term exists:** Chemotherapy does not distinguish engineered CAR-T cells from natural lymphocytes - giving lymphotoxic chemo *immediately after* CAR-T infusion wipes out the living drug you just infused! Meanwhile, subtracting `Influx_CAR_i` and adding `Efflux_CAR_i` conserves CAR-T cells strictly between blood and 3D tissue (and lets intratumorally injected CAR-T cells wash into blood `E_CAR_c` and seed `E_CAR_mem`).
- **Why this math form:** Putting `d_CAR_chemo` (with 2-way synergy/antagonism clamped by `max(0, ...)`) linearly on `E_CAR_c` and `E_CAR_mem` guarantees both pools remain strictly `>= 0`. Clinically, this creates an asymmetric sequencing constraint: chemo *before* CAR-T helps (opens `f_niche`, washes out before `t0`), whereas chemo *during/after* CAR-T kills `E_CAR_c` directly.
- **Edge case:** If CAR-T cells are injected intratumorally (`R_CAR_sys = 0`) and `k_eff_CAR_i > 0`, `+ Sum Efflux_CAR_i` gradually populates `E_CAR_c` and `E_CAR_mem` - creating systemic memory surveillance from a local needle injection.

**How the parts interact:** Parts A, B, and C capture the complete clinical life cycle of a living drug: pre-infusion lymphodepletion opens `f_niche` (Part A), chemo washes out before `t0` so `d_CAR_chemo` stays low (Part C), CAR-T cells expand and traffic into the tumor, and a long-lived `E_CAR_mem` reserve remains on guard after clearance (Part B).

**Symbol Intuition Table (Shared Across Equation 19.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `r_homeo_CAR` | A | Homeostatic blood expansion rate of circulating effector CAR-T cells | Higher values produce stronger post-lymphodepletion effector blood peaks (and higher off-tumor/CRS risk); `0` disables effector homeostatic growth |
| `r_homeo_mem` | A | Homeostatic blood expansion rate of circulating central memory CAR-T cells | Higher values expand the circulating memory pool when `f_niche > 0`; `0` keeps memory fueled solely by `k_to_mem` |
| `eta_dex_CAR` | A | Corticosteroid (`dex`) suppression of CAR-T expansion (`[0, 1]`) | Captures the trade-off of steroid CRS/ICANS rescue slowing down CAR-T proliferation; `0` means steroids do not suppress CAR-T growth |
| `k_to_mem` | B | Differentiation rate from circulating effector CAR-T to central memory CAR-T | Larger values bank more long-lived memory surveillance; `0` omits central memory formation completely |
| `r_react` | B | Maximum relapse reactivation rate converting memory CAR-T back into effectors | Higher values trigger a faster effector surge if target-positive tumor cells regrow; `0` prevents memory cells from reactivating |
| `K_react` | B | Half-maximal global CAR-target tumor burden (`Ag_CAR_tot`) for memory reactivation | Smaller `K_react` wakes memory CAR-T cells up earlier against small relapses; larger values require a bigger tumor burden to reactivate |
| `d_CAR_c0` | C | Natural turnover/death rate of circulating effector CAR-T cells | Higher values shorten effector persistence in blood once expansion subsides |
| `d_mem_0` | C | Natural turnover/death rate of central memory CAR-T cells (`d_mem_0 << d_CAR_c0`) | Smaller values allow durable long-term relapse surveillance without active tumor antigen |
| `d_CAR_chemo` | C | Chemotherapy-induced killing rate of circulating effector CAR-T cells | Forces lymphodepleting chemo to finish and wash out *before* CAR-T infusion; `0` if chemo spares effector CAR-T |
| `d_mem_chemo` | C | Chemotherapy-induced killing rate of circulating memory CAR-T cells | Higher values deplete banked memory surveillance during post-CAR-T chemo cycles; `0` if chemo spares memory CAR-T |

---

#### Equation 19.3: Solid-Tumor Entry Barrier and Conservative Neighbor Spread (`f_bar_i`, `Influx_CAR_i`, `J_CAR_A_i_to_j`, `CAR_nbr_flux`)

**Master equations:**

```text
Solid-tumor vascular entry barrier & blood exchange:
  f_bar_i(t)      = exp( -c_ecm_CAR * phi_ecm_i(t) ) * exp( -c_pres_CAR * max( 0, P_fluid_i(t) - P_0 ) )
  Influx_CAR_i(t) = k_inf_CAR_i * V_geom_i * f_bar_i(t) * ( 1 + eta_CAR_inf * h_lysis(t, i) ) * E_CAR_c(t)
  Efflux_CAR_i(t) = k_eff_CAR_i * E_CAR_iA(t)

Conservative neighbor-to-neighbor spread across shared face (i, j):
  J_CAR_A_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iA(t) / V_geom_i )
                    * ( D_CAR * exp( chi_CAR * ( h_lysis(t, j) - h_lysis(t, i) ) )
                        + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                    + rf_CAR * Q_fl_i_to_j * ( E_CAR_iA(t) / V_geom_i )

  J_CAR_X_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iX(t) / V_geom_i )
                    * ( D_CARX + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                    + rf_CAR * Q_fl_i_to_j * ( E_CAR_iX(t) / V_geom_i )

  CAR_nbr_flux_iA(t) = Sum over j in Nbr_i(t) of ( J_CAR_A_j_to_i(t) - J_CAR_A_i_to_j(t) )
  CAR_nbr_flux_iX(t) = Sum over j in Nbr_i(t) of ( J_CAR_X_j_to_i(t) - J_CAR_X_i_to_j(t) )
```

**High-level structure:** Circulating CAR-T cells trying to enter a solid tumor from blood must fight past both dense collagen and elevated tumor fluid pressure (Part A), while CAR-T cells already inside the tumor - especially from an intratumoral needle bolus - spread across neighbor faces via crawling, chemotaxis, solid-pressure pushing, and outward carrier-fluid flow with exact face conservation (Part B).

##### Part A - Dual Physical Exclusion Barrier (`f_bar_i`) and Vascular Trafficking (`Influx_CAR_i`, `Efflux_CAR_i`)

```text
f_bar_i(t)      = exp( -c_ecm_CAR * phi_ecm_i(t) ) * exp( -c_pres_CAR * max( 0, P_fluid_i(t) - P_0 ) )
Influx_CAR_i(t) = k_inf_CAR_i * V_geom_i * f_bar_i(t) * ( 1 + eta_CAR_inf * h_lysis(t, i) ) * E_CAR_c(t)
```

- **Why this term exists:** One of the biggest reasons CAR-T therapy cures blood cancers yet struggles in solid carcinomas is physical exclusion: thick desmoplastic collagen (`phi_ecm_i`) and high interstitial fluid pressure (`P_fluid_i > P_0`, Step 13) physically block circulating CAR-T cells from crossing out of blood vessels into the tumor interior.
- **Why this math form:**
  - *Product of two decaying exponentials in `(0, 1]`:* Both dense ECM (`c_ecm_CAR * phi_ecm_i`) and excess fluid pressure (`c_pres_CAR * max(0, P_fluid_i - P_0)`) smoothly choke off extravasation without ever flipping `Influx_CAR_i` negative; clamping pressure excess at `max(0, P_fluid_i - P_0)` ensures underfilled boxes (`P_fluid_i < P_0`) do not artificially amplify vascular entry past `1`.
  - *Octree invariance via `k_inf_CAR_i * V_geom_i`:* Scales influx linearly with box volume while keeping `f_bar_i` and `h_lysis` intensive, so splitting or merging boxes leaves total CAR-T entry invariant.
- **Edge case:** In a high-pressure fibrotic tumor (`f_bar_i << 1`), IV infusion struggles to get CAR-T cells inside - unless prior chemo/radiation lowers `P_fluid_i`, MMP degrades `phi_ecm_i`, or direct intratumoral injection (`R_CAR_inj`) bypasses `Influx_CAR_i` altogether.

##### Part B - Four-Mechanism Conservative Spread Out of a Needle Depot (`J_CAR_A_i_to_j`, `J_CAR_X_i_to_j`)

```text
J_CAR_A_i_to_j(t) = ( Area_ij / d_ij ) * exp( -c_ecm_CAR * phi_ecm_ij(t) ) * ( E_CAR_iA(t) / V_geom_i )
                  * ( D_CAR * exp( chi_CAR * ( h_lysis(t, j) - h_lysis(t, i) ) )
                      + mu_CAR_adv * max( 0, P_solid_i(t) - P_solid_j(t) ) )
                  + rf_CAR * Q_fl_i_to_j * ( E_CAR_iA(t) / V_geom_i )
```

- **Why this term exists:** When millions of CAR-T cells are injected directly into a few depot boxes (`w_CAR_i`), pure slow crawling (`D_CAR`) alone would leave them stuck inside the needle track. In reality, they disperse outward through four parallel physical mechanisms: (1) active crawling (`D_CAR`), (2) chemotaxis toward dying/necrotic `h_lysis` zones (`chi_CAR`), (3) solid-pressure pushing when dense CAR-T boluses overstuff the depot (`mu_CAR_adv`), and (4) passive convective carry by the outward injection carrier fluid (`rf_CAR * Q_fl_i_to_j`).
- **Why this math form:**
  - *Upwind density `E_CAR_iA(t) / V_geom_i` across every term:* Every outgoing flux is strictly non-negative and proportional to source box `i`'s cell density, guaranteeing `E_CAR_iA` never goes negative and ensuring flat equilibrium (`J_i_to_j = J_j_to_i`) across unequal-sized octree boxes when densities, pressures, and `h_lysis` match.
  - *Exact face conservation:* Subtracting `J_CAR_A_i_to_j` from box `i` and adding the exact same term to neighbor `j` guarantees zero CAR-T cells are created or lost during spatial dispersion.
  - *Exhausted pool `J_CAR_X_i_to_j`:* Exhausted CAR-T cells lose chemotaxis (`chi_CAR = 0`) and crawl slower (`D_CARX <= D_CAR`), yet still get passively pushed by solid pressure (`mu_CAR_adv`) and fluid flow (`rf_CAR * Q_fl_i_to_j`).
- **Edge case:** Because cells are far larger than small-molecule drugs, `rf_CAR` is typically small (`<< 1`), becoming important mainly during high-pressure intratumoral liquid injection (`Q_inj_i > 0`).

**How the parts interact:** Parts A and B directly contrast the two delivery routes: IV CAR-T is bottlenecked by `f_bar_i` at the tumor border (Part A), while intratumoral CAR-T skips `f_bar_i` and relies on Part B's combined pressure-pushing, carrier-fluid convection, and chemotaxis to spread from the needle site through the tumor mass.

**Symbol Intuition Table (Shared Across Equation 19.3)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `c_ecm_CAR` | A, B | Physical collagen/ECM barrier sensitivity blocking CAR-T entry and inter-box movement | Higher values trap CAR-T cells outside dense fibrotic stroma; `0` removes ECM hindrance |
| `c_pres_CAR` | A | Interstitial fluid-pressure exclusion sensitivity (`P_fluid_i - P_0`) blocking vascular entry | Higher values sharply suppress IV CAR-T extravasation into high-pressure tumor cores; `0` removes pressure exclusion |
| `k_inf_CAR_i` | A | Local vascular CAR-T extravasation rate constant per unit grid volume | High in well-perfused `Set_Nc`, near `0` in hypoxic `Set_Np`; `0` blocks direct blood entry into box `i` |
| `k_eff_CAR_i` | A | Local exit rate of active CAR-T cells returning from tissue back into blood `E_CAR_c` | Higher values shorten tissue retention and let intratumorally injected CAR-T spill into blood; `0` traps CAR-T locally |
| `eta_CAR_inf` | A | Fold-increase in CAR-T vascular recruitment driven by local lysis/DAMP alarms (`h_lysis`) | Higher values pull more blood CAR-T cells into actively dying tumor regions; `0` leaves entry unboosted by lysis |
| `D_CAR` | B | Active CAR-T cell tissue crawling diffusivity across shared box faces | Higher values help active CAR-T cells spread outward from depots and penetrate deeper into `Set_Np` cores; `0` disables active crawling |
| `D_CARX` | B | Exhausted CAR-T cell tissue diffusivity across shared box faces (`D_CARX <= D_CAR`) | Controls sluggish undirected drift of exhausted `E_CAR_iX` cells; `0` leaves exhausted cells moving only via pressure or fluid drag |
| `chi_CAR` | B | Chemotactic sensitivity steering active CAR-T crawling up local `h_lysis` gradients | Higher values guide active CAR-T cells selectively toward necrotic/dying tumor zones; `0` gives undirected crawling |
| `mu_CAR_adv` | B | Solid-pressure pushing mobility across shared faces (`P_solid_i - P_solid_j`) | Helps densely packed intratumoral CAR-T depots spread outward into lower-pressure neighbors; `0` disables pressure pushing |
| `rf_CAR` | B | Passive fluid-drag carry factor (`[0, 1]`) riding on Step 13's directed Darcy flow `Q_fl_i_to_j` | Non-zero values let injection carrier fluid sweep CAR-T cells outward from the needle track; `0` disables fluid carry |

---

#### Equation 19.4: Local CAR-T Proliferation, Solid-Tumor Exhaustion, and Voxel ODEs (`Prolif_CAR_i`, `mu_exh_CAR_i`, `mu_rec_CAR_i`, `dE_CAR_iA / dt`, `dE_CAR_iX / dt`)

**Master equations:**

```text
Prolif_CAR_i(t) = rho_CAR_loc * phi_crowd_imm_i(t) * ( 1 + g_IL2_CAR * h_IL2(t, i) )
                * ( 1 - eta_dex_CAR * h_dex(t, i) )
                * ( N_CAR_pos_i(t) / (K_prolif_CAR * V_geom_i + N_CAR_pos_i(t)) ) * E_CAR_iA(t)

mu_exh_CAR_i(t) = ( mu_tonic_CAR
                    + mu_ag_exh * ( N_CAR_pos_i(t) / (K_exh_CAR * V_geom_i + N_CAR_pos_i(t)) )
                    + mu_pdl1_CAR * phi_evade_i(t) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                * ( 1 + c_hyp_CAR * ( 1 - h_O2(t, i) ) + c_acid_CAR * h_add_acid(t, i) )

mu_rec_CAR_i(t) = mu_rec_CAR0 * ( 1 + g_rec_PD1_CAR * h_PD1(t, i) + g_rec_IL2_CAR * h_IL2(t, i) )

dE_CAR_iA / dt  = R_CAR_inj(t, i) + Influx_CAR_i(t) - Efflux_CAR_i(t) + Prolif_CAR_i(t)
                - mu_exh_CAR_i(t) * E_CAR_iA(t) + mu_rec_CAR_i(t) * E_CAR_iX(t)
                - ( d_CAR_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iA(t)
                + CAR_nbr_flux_iA(t)

dE_CAR_iX / dt  = mu_exh_CAR_i(t) * E_CAR_iA(t) - mu_rec_CAR_i(t) * E_CAR_iX(t)
                - ( d_CARX_loc0 + d_CAR_chemo(C_vec_i(t)) ) * E_CAR_iX(t)
                + CAR_nbr_flux_iX(t)
```

**High-level structure:** Active CAR-T cells multiply right inside tumor boxes whenever they encounter target-positive cancer cells (Part A), burn out from three distinct solid-tumor exhaustion mechanisms unless rescued by anti-PD-1 or IL-2 (Part B), and conserve local counts across active and exhausted states inside two coupled voxel ODEs (Part C).

##### Part A - Antigen-Driven, Crowding-Limited Local Expansion (`Prolif_CAR_i`)

```text
Prolif_CAR_i(t) = rho_CAR_loc * phi_crowd_imm_i(t) * ( 1 + g_IL2_CAR * h_IL2(t, i) )
                * ( 1 - eta_dex_CAR * h_dex(t, i) )
                * ( N_CAR_pos_i(t) / (K_prolif_CAR * V_geom_i + N_CAR_pos_i(t)) ) * E_CAR_iA(t)
```

- **Why this term exists:** Unlike conventional drugs that only dilute and decay after dosing, CAR-T is a **living drug** that self-amplifies specifically where target-positive cancer cells live (creating dramatic local expansion - and visible MRI pseudoprogression via `VolCell_i` in Step 11.1 - plus mitosis water demand in Eq. 11.4).
- **Why this math form:**
  - *Octree-invariant target saturation `N_CAR_pos_i / (K_prolif_CAR * V_geom_i + N_CAR_pos_i)`:* Dividing top and bottom by `V_geom_i` makes expansion depend purely on local target cell **density**, shutting off cleanly once target cells are cleared (`N_CAR_pos_i = 0`) and capping division speed at `rho_CAR_loc` in dense tumors.
  - *Mechanical crowding `phi_crowd_imm_i(t)`:* Prevents rapidly dividing CAR-T cells from packing a fixed Eulerian box past `phi_max_i`.
  - *IL-2 boost & steroid brake `(1 + g_IL2_CAR * h_IL2) * (1 - eta_dex_CAR * h_dex)`:* Captures combination synergy with local/systemic IL-2 and suppression during steroid CRS rescue.
- **Edge case:** In healthy margin boxes without cancer targets (`N_CAR_pos_i = 0`), local CAR-T proliferation stops cleanly (`Prolif_CAR_i = 0`).

##### Part B - Three-Pathway Solid-Tumor Exhaustion (`mu_exh_CAR_i`) and Reinvigoration (`mu_rec_CAR_i`)

```text
mu_exh_CAR_i(t) = ( mu_tonic_CAR
                    + mu_ag_exh * ( N_CAR_pos_i(t) / (K_exh_CAR * V_geom_i + N_CAR_pos_i(t)) )
                    + mu_pdl1_CAR * phi_evade_i(t) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                * ( 1 + c_hyp_CAR * ( 1 - h_O2(t, i) ) + c_acid_CAR * h_add_acid(t, i) )

mu_rec_CAR_i(t) = mu_rec_CAR0 * ( 1 + g_rec_PD1_CAR * h_PD1(t, i) + g_rec_IL2_CAR * h_IL2(t, i) )
```

- **Why this term exists:** Even after CAR-T cells penetrate a solid tumor, they frequently stall because of three additive exhaustion drivers unique to engineered receptors: (1) **tonic signaling** (`mu_tonic_CAR` - CAR receptors spontaneously clustering and burning out the cell even without antigen), (2) **chronic antigen overstimulation** (`mu_ag_exh` - nonstop target engagement in dense masses), and (3) **tumor PD-L1 checkpoint suppression** (`mu_pdl1_CAR * phi_evade_i`), all worsened by hypoxic and acidic solid cores.
- **Why this math form:** Separating the three pathways inside the first parentheses lets combination anti-PD-1 therapy (`1 - eta_PD1_CAR * h_PD1`) block *only* the PD-L1 pathway while honestly leaving tonic signaling and chronic antigen overstimulation intact - explaining why adding anti-PD-1 helps CAR-T in PD-L1-high tumors yet does not make CAR-T invincible. Multiplying by `K_exh_CAR * V_geom_i` preserves octree invariance, and using centered `h_add_acid` (Step 7a) guarantees normal arterial pH adds zero fake exhaustion.
- **Edge case:** Setting `mu_tonic_CAR` high models an unstable CAR construct that burns out quickly even in healthy tissue; setting `eta_PD1_CAR > 0` and `g_rec_PD1_CAR > 0` models the dual benefit of combining CAR-T with anti-PD-1 (blocking new PD-L1 exhaustion while reviving `E_CAR_iX -> E_CAR_iA`).

##### Part C - Coupled Active (`E_CAR_iA`) and Exhausted (`E_CAR_iX`) Voxel ODEs

```text
dE_CAR_iA / dt = R_CAR_inj + Influx_CAR_i - Efflux_CAR_i + Prolif_CAR_i
               - mu_exh_CAR_i * E_CAR_iA + mu_rec_CAR_i * E_CAR_iX - (d_CAR_loc0 + d_CAR_chemo) * E_CAR_iA + CAR_nbr_flux_iA
dE_CAR_iX / dt = mu_exh_CAR_i * E_CAR_iA - mu_rec_CAR_i * E_CAR_iX - (d_CARX_loc0 + d_CAR_chemo) * E_CAR_iX + CAR_nbr_flux_iX
```

- **Why this term exists:** Tracks living injected/infiltrated CAR-T cells across active killers and dormant exhausted reserves inside every 3D voxel.
- **Why this math form:** Exhaustion (`mu_exh_CAR_i * E_CAR_iA`) and reinvigoration (`mu_rec_CAR_i * E_CAR_iX`) transfer cells conservatively between the two pools, while every loss term multiplies its own state so both `E_CAR_iA` and `E_CAR_iX` stay strictly `>= 0`.
- **Edge case:** Because `E_CAR_iA + E_CAR_iX` enters `VolCell_i` (Step 11.1), even a mass of burned-out exhausted CAR-T cells continues occupying space and raising local pressure until they clear via `d_CARX_loc0`.

**How the parts interact:** Parts A and B create a classic solid-tumor race: inside a well-oxygenated rim, `Prolif_CAR_i` can outpace `mu_exh_CAR_i` and clear cancer cells rapidly; inside a hypoxic, acidic, PD-L1-rich core, `mu_exh_CAR_i` overtakes `Prolif_CAR_i` and turns infiltrating CAR-T cells into helpless `E_CAR_iX` unless anti-PD-1, IL-2, or tumor debulking tips the balance.

**Symbol Intuition Table (Shared Across Equation 19.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `rho_CAR_loc` | A | Peak local antigen-driven CAR-T division rate | Higher values create stronger in-tumor living-drug amplification (and larger CRS spikes in Step 16); `0` disables local CAR-T division |
| `K_prolif_CAR` | A | Half-maximal target cancer density for local CAR-T proliferation | Lower values keep CAR-T dividing rapidly even at low tumor density; higher values stall division sooner as tumor clears |
| `g_IL2_CAR` | A | Local IL-2 fold-boost to intratumoral CAR-T division | Amplifies local CAR-T burst when co-delivered with IL-2; `0` decouples CAR-T growth from IL-2 |
| `mu_tonic_CAR` | B | Spontaneous tonic CAR-T burnout rate (antigen-independent) | Higher values drain `E_CAR_iA` into `E_CAR_iX` even without tumor targets or PD-L1; `0` means no tonic exhaustion |
| `mu_ag_exh` | B | Peak chronic antigen-overstimulation exhaustion rate | Higher values accelerate CAR-T burnout in target-dense masses even under full anti-PD-1 blockade; `0` turns off antigen exhaustion |
| `K_exh_CAR` | B | Half-maximal target cancer density triggering antigen exhaustion | Lower values trigger chronic burnout at sparse tumor densities; higher values delay antigen exhaustion until burden is dense |
| `mu_pdl1_CAR` | B | Maximum tumor PD-L1 checkpoint exhaustion rate on CAR-T cells | Higher values speed up CAR-T burnout inside PD-L1-rich tumors; `0` makes CAR-T insensitive to PD-L1 exhaustion |
| `eta_PD1_CAR` | B | Local anti-PD-1 blockade efficiency relieving CAR-T exhaustion | Closer to `1` means local anti-PD-1 strongly blocks PD-L1 burnout; `0` means anti-PD-1 does not protect CAR-T |
| `c_hyp_CAR` | B | Hypoxia exhaustion multiplier driven by `(1 - h_O2)` | Higher values worsen CAR-T burnout inside oxygen-starved `Set_Np` cores; `0` decouples exhaustion from hypoxia |
| `c_acid_CAR` | B | Excess-acidosis exhaustion multiplier driven by `h_add_acid` | Higher values worsen CAR-T burnout inside acidic tumor cores; `0` decouples exhaustion from tissue acidity |
| `mu_rec_CAR0` | B | Baseline natural CAR-T reinvigoration rate (`E_CAR_iX -> E_CAR_iA`) | Higher values restore exhausted CAR-T cells faster; `0` makes CAR-T exhaustion strictly irreversible |
| `g_rec_PD1_CAR` | B | Local anti-PD-1 fold-boost to CAR-T exhaustion recovery | Higher values wake dormant `E_CAR_iX` back into active killers when anti-PD-1 arrives; `0` removes PD-1 reinvigoration |
| `g_rec_IL2_CAR` | B | Local IL-2 fold-boost to CAR-T exhaustion recovery | Higher values accelerate recovery of exhausted CAR-T cells under IL-2; `0` removes IL-2 reinvigoration |

---

#### Equation 19.5: Ratio-Dependent CAR-T Killing Hazard, Healthy-Margin Guard, and Epitope Spreading (`N_CAR_target_all_i`, `r_CAR_i`, `h_CAR`, `haz_death_CAR_i`)

```text
N_CAR_target_all_i(t) = N_cancer_i(t) + Sum over s in Set_healthy with alpha_CAR(s) > 0 of N_i,s(t)
r_CAR_i(t)            = E_CAR_iA(t) / ( N_CAR_target_all_i(t) + eps_T * V_geom_i )
h_CAR(t, i)           = ( r_CAR_i(t)^p_car ) / ( r_CAR_i(t)^p_car + r50_car^p_car )

haz_death_CAR_i(s, t) = A_CAR * alpha_CAR(s)
                      * ( 1 - b_pdl1_CAR * p_evade_eff(s) * ( 1 - eta_PD1_CAR * h_PD1(t, i) ) )
                      * h_CAR(t, i)
```

*(where `p_evade_eff(s) = p_evade(clone(s))` for `s in Set_cancer`, and `0` for `s in Set_healthy`)*

**Core idea:** Active CAR-T cells kill target-expressing cells based on the local effector-to-target ratio (`r_CAR_i`) - including any CAR-target-bearing healthy margin cells in the denominator so a handful of stray CAR-T cells cannot artificially wipe out healthy margin tissue - while automatically triggering secondary natural T-cell immunity (**epitope spreading**) through the deaths they cause.

**Why it is shaped this way:**
- **Why `N_CAR_target_all_i` includes healthy cells with `alpha_CAR(s) > 0`:** In Eq. 18.5, endogenous T cells ignore healthy tissue (`alpha_imm = 0`), so dividing by `N_cancer_i` alone works cleanly. For CAR-T, however, resident healthy margin cells (`Set_healthy`) can weakly express the CAR target (`alpha_CAR(lineage) > 0`) to model local on-target/off-tumor margin injury. If `r_CAR_i` only put `N_cancer_i` in the denominator, then in a pure healthy margin box (`N_cancer_i = 0`, `10,000` weakly target-positive healthy cells), `r_CAR_i` would divide by tiny `eps_T * V_geom_i` and explode - letting 5 stray CAR-T cells kill 10,000 healthy cells at full saturating speed `A_CAR * alpha_CAR`! Including target-expressing healthy cells in `N_CAR_target_all_i` preserves exact handling-time physics everywhere while staying octree scale-invariant.
- **Saturating ratio Hill curve `h_CAR(t, i) in [0, 1]`:** Caps per-cell killing hazard smoothly at `A_CAR` when CAR-T cells vastly outnumber targets (`r_CAR_i >> r50_car`), and throttles killing when CAR-T cells are overwhelmed by a dense mass (`r_CAR_i << r50_car`).
- **State-specific `alpha_CAR(s)` and `p_evade_eff(s)`:** Multiplying by `alpha_CAR(s)` instantly grants complete immunity to antigen-loss mutants (`alpha_CAR = 0`) and healthy lineages lacking the marker, while setting `p_evade_eff(s) = 0` for `Set_healthy` reflects that healthy cells do not deploy tumor-clone checkpoint evasion shields (`p_evade(clone)`), whereas PD-L1-high cancer clones shield themselves until local anti-PD-1 (`eta_PD1_CAR * h_PD1`) strips the shield away.
- **Emergent epitope spreading (no extra equations required):** Because `haz_death_CAR_i` adds straight into Step 7c's Stage 1 `death` hazard (and Step 7e's `immune_lysis` mode), every cancer cell killed by CAR-T generates real `TrueDeath_i,s(t, immune_lysis)` counts. Those deaths automatically feed `Prod_lysis` (Step 17c, recruiting macrophages and endogenous T cells) and `Ag_tot(t)` (Step 18a, priming systemic endogenous T cells `E_c` against *all* antigens `alpha_imm` of the dying cancer cells) - waking up the patient's own T cells to hunt down CAR-negative (`alpha_CAR = 0`) escape clones!

**Extreme-case checks:**
- *Antigen-negative escape clone (`alpha_CAR = 0`):* `haz_death_CAR_i = 0` identically; only chemotherapy, radiation, ablation, or epitope-spread endogenous T cells (`haz_death_Tcell_i`) can eliminate that clone.
- *Stray CAR-T cells in healthy margin (`N_cancer_i = 0`, `10,000` healthy cells with small `alpha_CAR = 0.05`, `E_CAR_iA = 5`):* `r_CAR_i ~ 5 / 10,000 = 0.0005` stays tiny, keeping `h_CAR` realistic and preventing unphysical margin collapse.
- *No active CAR-T cells (`E_CAR_iA = 0`):* `r_CAR_i = 0 -> h_CAR = 0 -> haz_death_CAR_i = 0`.

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `N_CAR_target_all_i(t)` | Total cancer cells plus CAR-target-expressing healthy cells in box `i` | Prevents `r_CAR_i` denominator blow-up in cancer-free healthy margin boxes |
| `r_CAR_i(t)` | Local active CAR-T-to-target cell ratio (`E_CAR_iA / (N_CAR_target_all_i + eps_T * V_geom_i)`) | Higher `r_CAR_i` (more `E_CAR_iA` or debulked targets) drives `h_CAR -> 1`; at `0`, `h_CAR = 0` |
| `r50_car` | Effector-to-target ratio needed for 50% of peak CAR-T killing speed | Higher `r50_car` requires more CAR-T cells per target; smaller `r50_car` means deadlier serial killing |
| `p_car` | Hill steepness exponent of ratio-dependent CAR-T killing | Higher `p_car` creates a sharper on/off killing threshold around `r50_car` |
| `A_CAR` | Peak CAR-T killing hazard rate (`1 / time`) at saturating ratio | Directly scales maximum per-cell CAR-T lethality; `0` disables CAR-T killing |
| `alpha_CAR(s)` | Target marker expression (`[0, 1]`) on cancer clone or healthy lineage | `0` grants total immunity (antigen escape or normal-tissue sparing); `> 0` on healthy margin models local bystander injury |
| `b_pdl1_CAR` | Maximum strength (`[0, 1]`) with which tumor checkpoints shield against CAR-T lysis | Higher values strengthen PD-L1 protection; `0` makes CAR-T killing insensitive to checkpoint shielding |
| `p_evade_eff(s)` | Effective checkpoint evasion level (`p_evade(clone(s))` for cancer; `0` for `Set_healthy`) | Higher tumor PD-L1 dampens CAR-T killing until local anti-PD-1 (`eta_PD1_CAR * h_PD1`) disinhibits it |

---

### Intuition for Step 20: Physical Interventions (Surgery, Ablation, and Radiotherapy)

*[<- Back to Step 20 Equations](#step-20-physical-interventions-surgery-ablation-and-radiotherapy)*

---

#### Equation 20.1: Surgical Resection Operator - Margin Excision, Cavity Filling, and PK/Octree Closure

**Master equations:**

```text
Tissue removal inside targeted 3D resection set i in Set_int (affected fraction f_int_i in [0, 1]):
  N_i,s(t_int+) ~ Binomial( N_i,s(t_int-), 1 - f_int_i )    (or Round( (1 - f_int_i) * N_i,s(t_int-) ))
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX, ECMamt_i, VolDead_i, VolOther_i, Amt_q(t_int-, i) by (1 - f_int_i)

Option A1 (Resection cavity retained, default):
  V_phys_remaining_i = ( 1 - f_int_i ) * V_phys_i(t_int-)
  VolFluid_i(t_int+) = max( VolFluid_min_i,
                            ( 1 - f_int_i ) * VolFluid_i(t_int-) + max( 0, V_geom_i - V_phys_remaining_i ) )
  - For i in Set_Nc \ Set_loc_q: subtract excised drug f_int_i * Amt_q(t_int-, i) from Amt_q(t_int-, c).
  - If f_int_i = 1: reclassify Set_Nc -> Set_Np (L_vasc_i -> 0) and subtract AV_q(i) from AV_q(c).

Option A2 (Sutured / closed excision):
  - Mark fully excised boxes (f_int_i = 1) inactive, subtract AV_q(i) and Amt_q from c if in Set_Nc,
    reconnect opposing margin boxes (update Nbr_i, Area_ij, d_ij, k_diff_q), and lock incomplete
    8-sibling groups touching the seam against 8-to-1 merges in Step 14.
```

**High-level structure:** Surgery physically cuts a chosen fraction `f_int_i` of all living, structural, and chemical material completely *out* of the patient (Part A), then resolves the vacated 3D box volume either by filling the cavity with neutral surgical fluid (Part B) or by deleting the boxes and stitching the margins together (Part C) while keeping blood drug mass and octree geometry strictly consistent.

##### Part A - Proportional Tissue Excision and Stochastic Surgical Margins (`f_int_i`)

```text
N_i,s(t_int+) ~ Binomial( N_i,s(t_int-), 1 - f_int_i )
Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX, ECMamt_i, VolDead_i, VolOther_i, Amt_q(t_int-, i) by (1 - f_int_i)
```

- **Why this term exists:** Unlike chemotherapy, ablation, or radiation, a scalpel removes cells, collagen scaffold, dead cores, immune cells, and local drug completely out of the body - so excised cells leave **zero** dead debris (`VolDead_inflow_i = 0`), release **zero** necrotic lysis toxins (`Prod_lysis = 0`), and generate **zero** antigen priming (`Ag_tot = 0`).
- **Why this math form:**
  - *Continuous fraction `f_int_i in [0, 1]`:* Setting `f_int_i = 1` inside the bulk tumor mass models complete macroscopic removal, while setting `0 < f_int_i < 1` along border boxes naturally captures **R0 vs. R1 surgical margins** (microscopic residual tumor cells left behind at the cut edge).
  - *Binomial survival draw `Binomial(N_i,s, 1 - f_int_i)`:* Keeps post-surgery cell counts exact integers and preserves crucial stochastic relapse risk - if a margin box holds 5 resistant stem-like cells and `f_int_i = 0.9`, some realizations clear all 5 (cure) while others leave 1–2 survivors that seed local recurrence.
- **Edge case:** Outside the surgical zone (`f_int_i = 0` or `i` not in `Set_int`), nothing changes; inside the full excision zone (`f_int_i = 1`), all cells, ECM, debris, and local drug drop identically to `0`.

##### Part B - Option A1: Fluid-Filled Resection Cavity and Hydration Floor Guard

```text
V_phys_remaining_i = ( 1 - f_int_i ) * V_phys_i(t_int-)
VolFluid_i(t_int+) = max( VolFluid_min_i,
                          ( 1 - f_int_i ) * VolFluid_i(t_int-) + max( 0, V_geom_i - V_phys_remaining_i ) )
```

- **Why this term exists:** On a fixed 3D Eulerian grid, simply zeroing out a box leaves `V_phys_i = 0`, which would trigger a massive artificial negative suction spike (`P_fluid_i = P_0 - K_fluid`) in Step 13. In real surgery, an unsutured resection cavity fills immediately with seroma / surgical fluid at atmospheric baseline pressure (`P_0`), and surrounding healthy tissue gradually relaxes inward (via Step 12's resting solid pressure) as fluid drains away.
- **Why this math form:**
  - *Inner `max(0, V_geom_i - V_phys_remaining_i)`:* Adds just enough seroma fluid to bring an underfilled cavity up to `V_phys_i(t_int+) = V_geom_i` (so `P_fluid_i = P_0`), while preventing a negative subtraction if a partially cut margin box (`0 < f_int_i < 1`) was so tightly overstuffed beforehand that `V_phys_remaining_i` still exceeds `V_geom_i`.
  - *Outer `max(VolFluid_min_i, ...)`:* Guarantees that scaling `VolFluid_i` by `(1 - f_int_i)` can never push free interstitial water below Step 11's hard floor `VolFluid_min_i`.
- **Edge case:** For a completely excised box (`f_int_i = 1`), `V_phys_remaining_i = 0`, so `VolFluid_i(t_int+) = V_geom_i` (a pure fluid-filled cavity with `phi_solid_i = 0`, `P_solid_i = 0`, and `P_fluid_i = P_0`).

##### Part C - Systemic PK Conservation and Option A2 Sutured Seam Lock

```text
For i in Set_Nc \ Set_loc_q: subtract f_int_i * Amt_q(t_int-, i) from Amt_q(t_int-, c)
If f_int_i = 1: reclassify Set_Nc -> Set_Np (L_vasc_i -> 0) and subtract AV_q(i) from AV_q(c)
```

- **Why this term exists:** If a well-perfused tumor box (`Set_Nc \ Set_loc_q`) holding neoadjuvant chemotherapy is cut out and dropped into a pathology tray, the drug trapped inside that tissue physically leaves the patient's body - and a hollow fluid cavity no longer contains functioning capillaries (`L_vasc_i -> 0`).
- **Why this math form:** Subtracting `f_int_i * Amt_q(t_int-, i)` from `Amt_q(t_int-, c)` conserves systemic drug mass for *both* partial margin cuts and full excisions without artificially concentrating blood plasma; when `f_int_i = 1`, subtracting `AV_q(i)` from `AV_q(c)` and moving `i` to `Set_Np` stops blood from treating the empty fluid cavity as a well-perfused organ. Under **Option A2** (deleting fully excised boxes to model stitched surgical closure), locking incomplete 8-sibling groups along the stitched seam protects Step 14's cuboidal octree merge rule from breaking.
- **Edge case:** Option A1 keeps the entire 3D octree intact with zero topological surgery on neighbor pointers, which is why it serves as the clean default.

**How the parts interact:** Surgery acts as an instantaneous zero-debris debulking operator - lowering `N_cancer_i` dramatically (which spikes the effector-to-target ratios `r_imm_i` and `r_CAR_i` in Steps 18–19 so adjuvant immunotherapy can finish off microscopic margin cells) without creating a necrotic core or systemic organ toxicity.

**Symbol Intuition Table (Shared Across Equation 20.1)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `Set_int` | A, B, C | Targeted 3D set of boxes undergoing surgical resection | Larger `Set_int` excises a wider region of tumor and margin; if empty, no resection occurs |
| `f_int_i` | A, B, C | Fraction of tissue physically removed from box `i` (`1` = full core excision, `< 1` = margin) | Higher `f_int_i` leaves fewer microscopic R1 residual cells; `0` leaves box `i` untouched |
| `V_phys_remaining_i` | B | Remaining physical tissue volume `(1 - f_int_i) * V_phys_i(t_int-)` after cutting | Determines how much seroma fluid is needed to refill the box back to `V_geom_i` |
| `VolFluid_i(t_int+)` | B | Post-resection fluid volume protected by `VolFluid_min_i` and `V_geom_i` | Prevents vacuum suction spikes (`P_fluid < P_0`) and hydration-floor violations at `t_int+` |
| `f_int_i * Amt_q(t_int-, i)` | C | Excised drug mass subtracted from central pool `c` (for `i in Set_Nc \ Set_loc_q`) | Keeps systemic blood concentration `C_q(t, c)` exact when neoadjuvant-treated tissue is removed |
| `AV_q(i)` | C | Apparent distribution volume subtracted from `AV_q(c)` when `i in Set_Nc \ Set_loc_q` is fully excised (`f_int_i = 1`) | Prevents the empty seroma cavity from remaining lumped inside the well-perfused blood pool |

---

#### Equation 20.2: In-Situ Local Ablation - In-Place Necrosis, Vascular Collapse, and Immediate Hooks

**Master equations:**

```text
In-place killing for every i in Set_int and s in Set_live:
  TrueDeath_ablate_i,s ~ Binomial( N_i,s(t_int-), f_int_i )   (or Round( f_int_i * N_i,s(t_int-) ))
  N_i,s(t_int+)        = N_i,s(t_int-) - TrueDeath_ablate_i,s
  Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX by (1 - f_int_i)

Immediate post-intervention hooks at t_int+ (with mode = ablation_necrosis):
  - Feed TrueDeath_ablate_i,s into VolDead_inflow_i, deathWaterRate_i (Eq. 11.5),
    Prod_lysis (Eq. 17.3), and Ag_tot (Eq. 18.1).
  - Add TrueDeath_ablate_i,s into TrueDeath_i,s(t + dt, ablation_necrosis) for next step's Step 1a.
  - Immediately update VolDead_i <- VolDead_i + VolDead_inflow_i,
    VolFluid_i <- VolFluid_i + deathWaterRate_i * dt, then recompute VolCell_i and V_phys_i.
  - In lethal core (f_int_i near 1): reclassify Set_Nc -> Set_Np (update AV_q(c), Amt_q(c)),
    drop L_vasc_i and k_inf_i toward 0, and leave ECMamt_i in place as denatured scaffold.
```

**High-level structure:** Unlike surgery, local ablation (cryoablation, RFA, microwave, HIFU) destroys cells **in place** regardless of cell cycle or drug resistance (Part A), turns the targeted mass into an avascular, debris-choked necrotic zone (Part B), and injects immediate volume and immune-alarm updates into the simulation timeline (Part C).

##### Part A - State-Agnostic In-Place Cell and Immune Destruction (`TrueDeath_ablate_i,s`)

```text
TrueDeath_ablate_i,s ~ Binomial( N_i,s(t_int-), f_int_i )
N_i,s(t_int+)        = N_i,s(t_int-) - TrueDeath_ablate_i,s
Scale Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX by (1 - f_int_i)
```

- **Why this term exists:** Extreme heat or freezing physically denatures proteins and shatters cell membranes indiscriminately - killing resting `G0` cells, stem-like `mat = 0` cells, hypoxic cells, and multi-drug-resistant clones alike, while also wiping out local immune cells sitting inside the burn/freeze zone.
- **Why this math form:** Unlike surgery (which simply deletes cells), recording `TrueDeath_ablate_i,s = N_i,s(t_int-) - N_i,s(t_int+)` explicitly tracks every single killed cell so its physical carcass, intracellular water, DAMP spill, and tumor antigens stay inside the patient. Using a spatial profile `f_int_i` (`~1` near the probe tip, tapering down in the sub-lethal transition rim) reproduces real thermal/cryo ablation zones cleanly.
- **Edge case:** In the transition rim (`0 < f_int_i < 1`), surviving cells sit right next to a huge cloud of newly released necrotic debris and DAMPs, directly testing whether local ablation triggers immune clearance of the rim or lets surviving rim clones regrow.

##### Part B - Denatured Scaffold and Microvascular Collapse (`Set_Nc -> Set_Np`, `L_vasc_i -> 0`)

```text
Lethal core (f_int_i near 1):
  Set_Nc -> Set_Np (update AV_q(c), Amt_q(c)),   L_vasc_i -> 0,   k_inf_i -> 0,   ECMamt_i retained
```

- **Why this term exists:** Cooking or freezing tissue thromboses and destroys blood capillaries inside the lethal core while leaving cooked collagen fibers (`ECMamt_i`) physically standing in place.
- **Why this math form:** Reclassifying ablated core boxes from `Set_Nc` to `Set_Np` (and moving their `AV_q(i)`, `Amt_q` out of central blood `c`) while dropping `L_vasc_i` and `k_inf_i` toward `0` captures real post-ablation pathophysiology: systemic drugs and blood macrophages can no longer jump straight into the dead core from capillaries - macrophages must infiltrate from the viable outer rim and gradually chew through `VolDead_i` via Eq. 11.6.
- **Edge case:** Retaining `ECMamt_i` keeps `phi_solid_i` realistic so the ablated mass shrinks gradually over weeks on simulated MRI (matching clinical post-ablation imaging) instead of vanishing instantaneously.

##### Part C - Immediate `t_int+` Bookkeeping (Closing Step 21's Timing Loop)

```text
Add TrueDeath_ablate_i,s into TrueDeath_i,s(t + dt, ablation_necrosis)
VolDead_i  <- VolDead_i  + VolDead_inflow_i
VolFluid_i <- VolFluid_i + deathWaterRate_i * dt
Recompute VolCell_i and V_phys_i
```

- **Why this term exists:** In Step 21's causal execution order, physical interventions run in Step 4 - *after* Step 2 has already finished updating Markov volumes for `[t, t + dt]`. If we waited for the next step without updating volumes immediately, `VolCell_i` would drop while `VolDead_i` and `VolFluid_i` stayed stale, causing a one-step volume conservation leak and a false pressure drop at the start of the next step.
- **Why this math form:** Immediately transferring the exact pre-death integer-cell volume into `VolDead_i` (fraction `gamma_debris`) plus `VolFluid_i` (fraction `1 - gamma_debris`) preserves integer-cell physical volume identically at `t_int+` (with killed continuous immune pools omitted from `VolDead_inflow_i`). Adding `TrueDeath_ablate_i,s` into `TrueDeath_i,s(t + dt, ablation_necrosis)` guarantees that the very next step's Step 1a fires a massive **in-situ vaccine** burst into `Prod_lysis` (Step 17c) and `Ag_tot` (Step 18a) - especially strong for cryoablation, where intact frozen-thawed tumor antigens carry high `w_imm(ablation_necrosis)` to prime systemic T cells!
- **Edge case:** Because `deathWaterRate_i * dt >= 0`, immediate post-ablation fluid release can never violate `VolFluid_min_i`; instead, it naturally creates localized post-ablation edema (`P_fluid_i` rise) as ruptured necrotic cells spill water.

**How the parts interact:** Contrasting Equations 20.1 and 20.2 reveals why surgery and ablation behave completely differently in combination with immunotherapy: surgery removes the mass cleanly without immune priming, whereas ablation leaves behind an avascular, slowly clearing necrotic depot that acts as a massive antigen-and-DAMP beacon (`Ag_tot`, `Prod_lysis`) capable of sparking systemic T-cell synergy with checkpoint inhibitors.

**Symbol Intuition Table (Shared Across Equation 20.2)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `TrueDeath_ablate_i,s` | A, C | Integer count of live cells killed in place inside box `i` at `t_int` | Converts live volume directly into `VolDead_i` + spilled water and feeds next step's `Prod_lysis` and `Ag_tot` |
| `ablation_necrosis` | B, C | Dedicated death-mode tag for thermal/cryo ablation | Carries high `sigma_lysis` and high `w_imm` (cryoablation in-situ vaccine priming) with low `gamma_debris` |
| `L_vasc_i` | B | Local vascular hydraulic conductance per unit volume | Dropped toward `0` in lethal core (`f_int_i ~ 1`) to halt capillary fluid exchange after thermal/cryo microvascular collapse |
| `k_inf_i` | B | Local vascular T-cell extravasation rate per unit volume | Dropped toward `0` in lethal core (`f_int_i ~ 1`) to block direct blood T-cell entry after microvascular collapse |
| `ECMamt_i` | B | Denatured collagen scaffold left standing inside the ablated core | Keeps solid packing and MRI-visible mass realistic while macrophages slowly clear `VolDead_i` |

---

#### Equation 20.3: Radiotherapy Oxygen Enhancement Ratio (OER) and State-Specific Effective Dose (`OER_factor_i`, `d_eff_i,s`)

```text
OER_factor_i(t_rad) = ( 1 + (OER_max - 1) * h_O2(t_rad, i) ) / OER_max
d_eff_i,s           = d_rad_i * OER_factor_i(t_rad) * s_rad(s)
```

**Core idea:** The exact same physical radiation dose (`d_rad_i` in Gy) does far more biological DNA damage to well-oxygenated dividing cells than to oxygen-starved or radioresistant cells, so we scale raw dose into a state- and oxygen-specific effective dose `d_eff_i,s` before computing lethality or DNA breaks.

**Why it is shaped this way:**
- **Why oxygen multiplies radiation (`OER_factor_i`):** Ionizing radiation creates free radicals on DNA; dissolved molecular oxygen chemically "fixes" (locks in) those breaks so they cannot immediately recombine. Hypoxic `Set_Np` cores lack oxygen, making them `2.5` to `3.0` times more radioresistant (`OER_max ~ 2.5-3.0`) than normoxic rim boxes.
- **Exact endpoint normalization of `(1 + (OER_max - 1) * h_O2) / OER_max`:**
  - *When `h_O2 = 1` (well-oxygenated normoxic box):* Numerator equals `1 + OER_max - 1 = OER_max`, dividing by `OER_max` gives `OER_factor_i = 1` cleanly (full standard radiosensitivity, matching normoxic lab calibration curves).
  - *When `h_O2 = 0` (severe anoxia in `Set_Np` core):* Numerator equals `1`, giving `OER_factor_i = 1 / OER_max` (exact `OER_max`-fold dose reduction - never dropping to `0` because direct-ionizing radiation hits still occur even in total absence of oxygen).
- **State radiosensitivity multiplier `s_rad(s) > 0`:** Encodes cell-cycle, clonal, and stemness radiosensitivity in one clean factor: highest in `phase = G2M` (condensed mitotic chromosomes are acutely fragile), intermediate in `G1`/`G0`, lowest in `phase = S` (homologous recombination rapidly repairs breaks), and lower for radioresistant mutant clones or stem-like states (`mat = 0`).

**Extreme-case checks:**
- *Zero beam dose (`d_rad_i = 0`, outside radiation field):* `d_eff_i,s = 0`, so both prompt kill and DNA jumps vanish identically.
- *Hypoxic sanctuary core (`h_O2 -> 0`) holding `S`-phase stem-like cells (small `s_rad(s)`):* `d_eff_i,s` shrinks sharply, creating realistic hypoxic/stem radioresistance until earlier fractions kill normoxic outer cells and allow oxygen to diffuse deeper (**reoxygenation**).

**Symbol Intuition Table**

| Symbol | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :--- | :--- |
| `d_rad_i` | Physical radiation dose delivered to voxel `i` at fraction time `t_rad` (in Gy) | Directly scales `d_eff_i,s`; `0` outside the beam path |
| `OER_max` | Maximum Oxygen Enhancement Ratio (typically `2.5` to `3.0`) | Higher `OER_max` makes hypoxic `Set_Np` cores even more radioresistant (`1 / OER_max`) relative to normoxic tissue |
| `h_O2(t_rad, i)` | Local oxygen Hill response at the instant of irradiation (Step 7a / Step 9 Cat. 2) | Rising from `0` to `1` increases `OER_factor_i` linearly from `1 / OER_max` up to `1` |
| `s_rad(s)` | Intrinsic radiosensitivity multiplier of cell state `s` (`phase`, `clone`/`lineage`, `mat`) | Highest in `G2M`, lowest in `S` phase and stem/resistant clones; directly scales effective biological dose |
| `d_eff_i,s` | Oxygen- and state-adjusted effective biological dose (Gy-equivalent) | Feeds both the prompt Linear-Quadratic kill (Eq. 20.4A) and sub-lethal `dmg_DNA` jumps (Eq. 20.4B) |

---

#### Equation 20.4: Radiotherapy Prompt Linear-Quadratic Kill and Truncated-Poisson `dmg_DNA` Jumps

**Master equations:**

```text
Step 1 at t_rad - Prompt irreparable lethal hit (Linear-Quadratic term):
  p_lethal_i,s      = 1 - exp( -( alpha_rad(s) * d_eff_i,s + beta_rad(s) * d_eff_i,s^2 ) )
  TrueDeath_rad_i,s ~ Binomial( N_i,s(t_rad-), p_lethal_i,s )
  N_i,s_surv        = N_i,s(t_rad-) - TrueDeath_rad_i,s

Step 2 at t_rad - Sub-lethal upward dmg_DNA jump for survivors N_i,s_surv:
  mu_dna_i,s = lam_dna1(s) * d_eff_i,s + lam_dna2(s) * d_eff_i,s^2
  jump_max   = max_DNA - dmg_DNA(s)

  If jump_max = 0: all N_i,s_surv stay at dmg_DNA = max_DNA.
  If jump_max > 0:
    p_jump_i,s(jump_r)   = exp( -mu_dna_i,s ) * ( mu_dna_i,s^jump_r / jump_r! )   for jump_r = 0, ..., jump_max - 1
    p_jump_i,s(jump_max) = 1 - Sum over jump_r = 0 to (jump_max - 1) of p_jump_i,s(jump_r)

    ( J_rad_i,s,0, ..., J_rad_i,s,jump_max ) ~ Multinomial( N_i,s_surv, ( p_jump_i,s(0), ..., p_jump_i,s(jump_max) ) )
    Move each J_rad_i,s,jump_r into s_jump with dmg_DNA(s_jump) = dmg_DNA(s) + jump_r
    (update cellSize_i,s_jump simultaneously from pre-radiation cellSize_i,s(t_rad-)).
```

**High-level structure:** At each fraction `t_rad`, split radiation action cleanly into two sequential steps: first remove cells suffering immediate irreparable lethal damage via the classic Linear-Quadratic survival law (Part A), then push surviving cells upward along the discrete `dmg_DNA` axis using an exact truncated-Poisson jump distribution (Part B) so delayed death, repair, senescence, and chemoradiation synergy unfold naturally through the existing Markov chain between fractions (Part C).

##### Part A - Prompt Irreparable Linear-Quadratic Kill (`p_lethal_i,s`, `TrueDeath_rad_i,s`)

```text
p_lethal_i,s      = 1 - exp( -( alpha_rad(s) * d_eff_i,s + beta_rad(s) * d_eff_i,s^2 ) )
TrueDeath_rad_i,s ~ Binomial( N_i,s(t_rad-), p_lethal_i,s )
N_i,s_surv        = N_i,s(t_rad-) - TrueDeath_rad_i,s
```

- **Why this term exists:** A single ionizing radiation track can shatter both DNA strands at once (linear `alpha_rad * d_eff`), and two separate nearby sub-lethal breaks can interact into a lethal chromosomal aberration (quadratic `beta_rad * d_eff^2` - which grows rapidly at high single-fraction doses like SBRT).
- **Why this math form:**
  - *Poisson zero-hit survival `exp(-(alpha * d + beta * d^2))`:* This is the foundational Linear-Quadratic (LQ) model of clinical radiobiology, bounded strictly in `[0, 1)` for all doses `d_eff >= 0`.
  - *Joint calibration discipline (no double-counting):* Crucially, `alpha_rad(s)` and `beta_rad(s)` here govern **only** prompt, irreparable deaths occurring immediately at `t_rad` (fed into Steps 11, 17c, and 18a with `mode = rad_death`). Delayed clonogenic death (cells attempting mitosis with broken DNA and dying via mitotic catastrophe or apoptosis over the next 24–72 hours) is handled by Step 7's Markov chain after Part B's `dmg_DNA` jump - so total LQ kill across prompt + delayed pathways is calibrated jointly without counting the same cell death twice.
- **Edge case:** At low fraction doses (`d_eff` small), `beta_rad * d_eff^2` is tiny and linear `alpha_rad * d_eff` dominates; at high hypofractionated doses (`d_eff` large), the quadratic `d_eff^2` term dominates steeply.

##### Part B - Exact Truncated-Poisson `dmg_DNA` Jump for Survivors (`mu_dna_i,s`, `p_jump_i,s`)

```text
mu_dna_i,s           = lam_dna1(s) * d_eff_i,s + lam_dna2(s) * d_eff_i,s^2
jump_max             = max_DNA - dmg_DNA(s)
p_jump_i,s(jump_r)   = exp( -mu_dna_i,s ) * ( mu_dna_i,s^jump_r / jump_r! )   for jump_r = 0, ..., jump_max - 1
p_jump_i,s(jump_max) = 1 - Sum over jump_r = 0 to (jump_max - 1) of p_jump_i,s(jump_r)
```

- **Why this term exists:** Most cells hit by a standard `2 Gy` fraction do not die instantly on the treatment table - they survive the impulse carrying broken DNA, which pushes them upward into higher `dmg_DNA` states while keeping their `dmg_phys`, `phase`, `clone`/`lineage`, and `mat` unchanged.
- **Why this math form:**
  - *Expected break intensity `mu_dna_i,s`:* Mirrors the LQ track physics (`lam_dna1 * d_eff` for single-track breaks, optional `lam_dna2 * d_eff^2` for two-track breaks; set `lam_dna2 = 0` for a simpler linear rate).
  - *Why truncated-Poisson instead of an unbounded Poisson draw:* Discrete `dmg_DNA` caps at `max_DNA`, leaving maximum upward headroom `jump_max = max_DNA - dmg_DNA(s)`. Putting all tail probability `P(Poisson >= jump_max)` into the final bucket `p_jump_i,s(jump_max) = 1 - Sum_{r=0..jump_max-1} p_jump_i,s(r)` ensures every probability is strictly non-negative, the vector sums identically to `1`, and no cell ever jumps past `max_DNA`.
  - *Multinomial integer conservation:* Drawing `(J_rad_i,s,0, ..., J_rad_i,s,jump_max)` via Multinomial guarantees `Sum_{r} J_rad_i,s,r = N_i,s_surv` identically - every surviving cell lands in an exact valid integer state.
- **Edge case:** If a cell is already at maximum DNA damage (`dmg_DNA(s) = max_DNA`, so `jump_max = 0`), all `N_i,s_surv` stay cleanly at `max_DNA` without evaluating any sum.

##### Part C - Simultaneous Volume Conservation, Open Vessels, and the Emergent "4 R's" of Radiobiology

- **Simultaneous `cellSize_i,s_jump` update:** Because cells from `dmg_DNA = 0`, `1`, and `2` can all jump into `dmg_DNA = 2` at the exact same instant `t_rad`, computing the count-weighted average cell size simultaneously from pre-radiation `cellSize_i,s(t_rad-)` (including cells staying at `jump_r = 0`) ensures total cellular volume `VolCell_i` is conserved independently of loop order.
- **Why vessels stay open (unlike ablation in Eq. 20.2):** Standard fractionated doses (`~1.8-2.5 Gy`) do *not* collapse `Set_Nc` capillaries (`L_vasc_i` and `k_inf_i` remain intact; vascular injury only triggers optionally at ultra-high single-fraction SBRT `> 8-10 Gy`).
- **Four classic radiobiology phenomena that emerge automatically between fractions (zero extra equations needed):**
  1. **Repair (Fractionation advantage):** Between daily fractions, healthy margin cells (`Set_healthy`) repair `dmg_DNA -> dmg_DNA - 1` faster in Step 7 than repair-defective cancer clones.
  2. **Reoxygenation:** Early fractions kill normoxic outer cells, lowering `k_bind_O2` so arterial oxygen from intact `Set_Nc` vessels diffuses deeper into `Set_Np`, raising `OER_factor_i` for later fractions.
  3. **Redistribution:** Preferentially killing `G2M` cells and stalling damaged cells in cycle phases shifts surviving `S`-phase cells into sensitive phases before the next fraction.
  4. **Chemoradiation & Radio-immunotherapy synergy:** DNA-repair inhibitors (cisplatin, PARP inhibitors) slow `dmg_DNA` repair in Step 7, turning sub-lethal radiation jumps lethal, while `TrueDeath_rad_i,s` with high `w_imm(rad_death)` feeds `Ag_tot` (Step 18a) for systemic **abscopal** T-cell priming!

**How the parts interact:** Part A and Part B split immediate physical destruction from sub-lethal genomic damage cleanly, plugging radiotherapy straight into the exact same `dmg_DNA` Markov machinery used by DNA-damaging chemotherapy - so fractionation schedules, concurrent chemoradiation, and radiation-immunotherapy sequencing all interact through one unified biological engine.

**Symbol Intuition Table (Shared Across Equation 20.4)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `alpha_rad(s)` | A | Linear (single-track) prompt lethal LQ radiation sensitivity (`1 / Gy`) | Raises immediate cell kill at `t_rad` linearly with `d_eff_i,s` (dominant at small fraction doses); `0` removes single-track prompt kill |
| `beta_rad(s)` | A | Quadratic (two-track) prompt lethal LQ radiation sensitivity (`1 / Gy^2`) | Raises immediate cell kill as `d_eff_i,s^2`, making large single fractions much deadlier; `0` leaves purely linear prompt kill |
| `p_lethal_i,s` | A | Prompt irreparable lethal kill probability at fraction time `t_rad` | Larger values shift killing from delayed Markov pathways into immediate `rad_death`; `0` means no prompt kill |
| `N_i,s_surv` | A, B | Integer count of state `s` cells surviving the prompt lethal hit | Sets the exact survivor count entering the sub-lethal `dmg_DNA` jump draw; if `0`, no cells remain to jump |
| `lam_dna1(s)` | B | Linear (single-track) sub-lethal DNA-break rate parameter (`1 / Gy`) | Pushes more survivors into higher `dmg_DNA` states (driving arrest, senescence, or delayed death); `0` removes linear sub-lethal breaks |
| `lam_dna2(s)` | B | Quadratic (two-track) sub-lethal DNA-break rate parameter (`1 / Gy^2`) | Amplifies sub-lethal `dmg_DNA` jumps steeply at high fraction doses; `0` reduces `mu_dna_i,s` to a purely linear rate |
| `mu_dna_i,s` | B | Expected upward `dmg_DNA` jump intensity (`lam_dna1 * d_eff + lam_dna2 * d_eff^2`) | Higher values shift truncated-Poisson mass toward `jump_max`; if `0`, all survivors stay at `jump_r = 0` |
| `jump_max` | B | Remaining upward DNA-damage headroom (`max_DNA - dmg_DNA(s)`) | Caps jumps so no cell exceeds `max_DNA`; if `0`, cells are already at `max_DNA` and stay there |
| `J_rad_i,s,jump_r` | B, C | Exact integer count of surviving state `s` cells jumping up by `jump_r` levels | Conserves `N_i,s_surv` identically across `jump_r = 0..jump_max` and feeds simultaneous count-weighted `cellSize` conservation |

---

#### Equation 20.5: Local Immune Pool and Organ-at-Risk (OAR) Radiation Impulses

**Master equations:**

```text
1) Local continuous immune pools Pool_i in {Mac_i, E_iA, E_iX, E_CAR_iA, E_CAR_iX} inside box i:
   d_eff_i,Pool   = d_rad_i * OER_factor_i(t_rad)
   Pool_i(t_rad+) = Pool_i(t_rad-) * exp( -( alpha_rad_Pool * d_eff_i,Pool + beta_rad_Pool * d_eff_i,Pool^2 ) )

2) Slow or non-dividing healthy organs org in {heart, kidney, liver, nerves, lung, gut, neuro} (Step 15b):
   Dmg_org(t_rad+) = Dmg_org(t_rad-) + kap_rad_org * ( alpha_rad_org * d_rad_org + beta_rad_org * d_rad_org^2 )

3) Fast-renewing Friberg tissues u in {neutrophils, platelets, RBCs, lymphocytes, GI_mucosa, oral_mucosa} (Step 15a):
   Stem_u(t_rad+)  = Stem_u(t_rad-) * exp( -( alpha_rad_u * d_rad_u + beta_rad_u * d_rad_u^2 ) )
```

**High-level structure:** Radiation beams inevitably pass through local immune infiltrates inside the tumor (Part A) and nearby healthy Organs-at-Risk (Parts B and C), so each fraction applies a matching Linear-Quadratic impulse directly to those three host compartments without needing any separate toxicity subsystem.

##### Part A - Local Interphase Radiation Kill on Continuous Immune Pools (`Pool_i`)

```text
d_eff_i,Pool   = d_rad_i * OER_factor_i(t_rad)
Pool_i(t_rad+) = Pool_i(t_rad-) * exp( -( alpha_rad_Pool * d_eff_i,Pool + beta_rad_Pool * d_eff_i,Pool^2 ) )
```

- **Why this term exists:** Lymphocytes (both endogenous T cells `E_iA, E_iX` and engineered CAR-T cells `E_CAR_iA, E_CAR_iX`) are among the most radiosensitive cells in the human body - undergoing rapid interphase apoptosis even at modest doses - whereas tissue macrophages (`Mac_i`) are comparatively radioresistant.
- **Why this math form:** Multiplying each continuous ODE pool directly by its LQ survival fraction `exp(-(alpha * d_eff + beta * d_eff^2))` keeps every pool strictly non-negative and respects local oxygen (`OER_factor_i`). Assigning high `alpha_rad_Pool` to T/CAR-T pools and lower `alpha_rad_Pool` to `Mac_i` creates a vital clinical **radio-immunotherapy sequencing trade-off**: irradiating *before* CAR-T or T-cell peak infiltration primes antigens (`Ag_tot`) and lowers tumor burden without killing the incoming immune cells, whereas irradiating *during* peak local CAR-T infiltration wipes out local `E_CAR_iA` right inside the beam!
- **Edge case:** Setting `d_rad_i = 0` leaves `Pool_i(t_rad+) = Pool_i(t_rad-)` untouched.

##### Part B - Slow Organ-at-Risk (OAR) Linear-Quadratic Damage Impulse (`Dmg_org`)

```text
Dmg_org(t_rad+) = Dmg_org(t_rad-) + kap_rad_org * ( alpha_rad_org * d_rad_org + beta_rad_org * d_rad_org^2 )
```

- **Why this term exists:** In clinical radiation oncology, beams entering and exiting the body deposit collateral dose `d_rad_org` into nearby vital organs (heart, lungs, spinal nerves, liver, kidneys, gut) - creating late toxicities like radiation pneumonitis, pericarditis, or myelopathy that cap total allowable dose and fraction size.
- **Why this math form:** Adding the LQ damage impulse directly into Step 15b's existing `Dmg_org` state automatically delivers three classic clinical results at once:
  1. *LQ fractionation sparing of late-responding organs:* Slow/late-responding organs have small `alpha_rad_org / beta_rad_org` (large quadratic `beta_rad_org`), so splitting `60 Gy` into `30 x 2 Gy` fractions inflicts dramatically less `beta * d_rad_org^2` damage than `3 x 20 Gy`!
  2. *Inter-fraction repair:* Step 15b's existing `-k_rep_org * Dmg_org` term automatically governs organ recovery between daily fractions.
  3. *Cross-modality stacking:* Radiation heart/liver/kidney injury stacks directly on top of chemo, irAE, and CAR-T injury against the exact same `Dmg_org <= Dmg_org_max` safety ceiling (and slows PK clearance via Step 15c if liver or kidneys are irradiated).
- **Edge case:** If an organ lies outside the radiation beam (`d_rad_org = 0`), its damage jump is `0`.

##### Part C - Fast-Renewing Friberg Tissue Stem-Cell Depletion (`Stem_u`)

```text
Stem_u(t_rad+) = Stem_u(t_rad-) * exp( -( alpha_rad_u * d_rad_u + beta_rad_u * d_rad_u^2 ) )
```

- **Why this term exists:** Beams crossing active bone marrow (e.g., pelvic or spinal irradiation) or mucosal linings (`GI_mucosa`, `oral_mucosa` in head-and-neck or abdominal radiotherapy) acutely deplete dividing stem cells `Stem_u`, causing delayed drops in blood counts or severe mucositis days later.
- **Why this math form:** Applying the LQ survival multiplier directly to `Stem_u` (the top compartment of Step 15a's Friberg transit pipeline) automatically produces both the realistic clinical **maturation lag** (`MTT_u`) before mature functional counts `W_u` hit bottom and the homeostatic rebound `(W_u0 / W_u)^gamma_u` during recovery - while combining seamlessly with concurrent myelosuppressive chemotherapy against `W_u >= W_u_crit`.
- **Edge case:** If the beam misses a Friberg tissue (`d_rad_u = 0`), `Stem_u(t_rad+) = Stem_u(t_rad-)` unchanged.

**How the parts interact:** Parts A, B, and C close the full clinical radiation optimization problem: pushing voxel dose `d_rad_i` or fraction size higher kills more hypoxic tumor cells (Eq. 20.4), but simultaneously depletes infiltrating T/CAR-T cells (Part A), drives quadratic late-organ injury `beta_rad_org * d_rad_org^2` toward `Dmg_org_max` (Part B), and suppresses marrow/mucosa via `Stem_u` (Part C) - forcing realistic spatial beam shaping, daily fractionation, and careful timing relative to chemo and immunotherapy.

**Symbol Intuition Table (Shared Across Equation 20.5)**

| Symbol | Part | Physical / Biological Role | If This Increases (or Equals 0)... |
| :--- | :---: | :--- | :--- |
| `alpha_rad_Pool` | A | Linear (single-track) interphase radiation kill sensitivity for local `Mac`, T-cell, and CAR-T pools (`1 / Gy`) | High for radiosensitive T/CAR-T cells (penalizes radiating *during* peak infiltration); lower for macrophages; `0` removes linear kill |
| `beta_rad_Pool` | A | Quadratic (two-track) radiation kill sensitivity for local immune pools (`1 / Gy^2`) | Amplifies immune-pool kill nonlinearly at high single-fraction doses (e.g., SBRT); `0` leaves purely linear kill |
| `d_rad_org` | B | Equivalent radiation beam dose deposited in slow healthy organ `org` (Gy) | Directly pushes `Dmg_org` toward `Dmg_org_max` (and slows liver/kidney PK clearance in Step 15c); `0` means organ is outside the beam |
| `kap_rad_org` | B | Scaling factor converting slow-organ LQ radiation hit into normalized `Dmg_org` units | Higher values make a given beam dose consume a larger share of `Dmg_org_max`; `0` means organ damage ignores radiation |
| `alpha_rad_org` | B | Linear (single-track) radiation injury sensitivity of slow organ `org` (`1 / Gy`) | Drives proportional injury across all fraction sizes; typically small relative to `beta_rad_org` in late-responding organs |
| `beta_rad_org` | B | Quadratic (two-track) radiation injury sensitivity of slow organ `org` (`1 / Gy^2`) | Large `beta_rad_org` (low `alpha / beta ~ 2–3 Gy`) heavily penalizes large single fractions, driving daily fractionation sparing |
| `d_rad_u` | C | Equivalent radiation beam dose intersecting fast-renewing Friberg tissue `u` (Gy) | Drops `Stem_u` immediately at `t_rad+`, producing a delayed `W_u` nadir (`MTT_u` later) that stacks with chemo; `0` leaves tissue untouched |
| `alpha_rad_u` | C | Linear (single-track) radiation kill sensitivity of Friberg stem cells `Stem_u` (`1 / Gy`) | Deepens stem-cell depletion across standard daily fractions; `0` removes linear stem kill |
| `beta_rad_u` | C | Quadratic (two-track) radiation kill sensitivity of Friberg stem cells `Stem_u` (`1 / Gy^2`) | Steeply increases stem-cell kill under large single-fraction doses; `0` leaves purely linear stem kill |

---


## Parameter Overview

Because this model links cellular transitions, 3D tissue mechanics, whole-body drug transport, organ toxicity, and immune dynamics, it contains a large number of parameters. To make future calibration organized rather than chaotic, we group all parameters into seven main families based on what they control and where their values come from.

### Parameter Families and Data Sources

| Parameter Family | Examples of Symbols | Primary Source | Difficulty to Measure |
| :--- | :--- | :--- | :--- |
| **1. Geometry, Perfusion, and Initial Tissue Map** | `V_cell_tumor`, `V_geom_i`, `Set_Nc`, `Set_Np`, `VolECM_i`, `VolDead_i`, `Img_i`, `Perfusion_scan` | Patient MRI/CT perfusion scans and baseline histology biopsies | Low to Medium |
| **2. Single-Cell State Rates, Drug PD, and Radiation Response** | `haz0`, `Beta_mult`, `Beta_int`, `Add_haz`, `Add_int`, `EC50_q`, `hill_q`, `baseCellSize_s`, `beta_vol_s,q`, `tau_vol_s`, `alpha_rad`, `beta_rad`, `s_rad`, `lam_dna1`, `lam_dna2` | Parallel lab experiments on the patient's own biopsy cells (cell cultures, 3D organoids, dose-response and time-lapse assays) | Medium (high experimental volume, but directly measurable in lab) |
| **3. Cellular Secretion, Motility, and Death Modes** | `ecmProd_s`, `p_mmp_s`, `p_acid_s`, `g_hyp_acid_s`, `gamma_debris`, `sigma_lysis`, `sigma_sasp_s`, `D_mot_s`, `c_ecm_mig_s`, `chi_mig_s,q` | Patient cell assays (microfluidic migration chambers, metabolic/acid assays, microscopy of apoptosis vs. necrosis) | Medium |
| **4. Systemic PK, Metabolites, and Organ Toxicity** | `AV_q`, `k_elim_q0`, `psi_liver_q`, `psi_kidney_q`, `frac_met`, `k_tr_u`, `k_circ_u`, `gamma_u`, `kap_org_q`, `k_rep_org`, `W_u0` | Clinical pharmacology literature, population PK/PD tables, and patient blood tests (blood counts, liver/kidney panels) | Low to Medium (well studied in clinical oncology) |
| **5. Tissue Mechanics and Transport Coupling** | `K_solid`, `K_fluid`, `phi_0`, `phi_max_i`, `gamma_p`, `mu_adv_s`, `kappa_fl_0`, `c_perm`, `L_vasc_i`, `L_lymph_i`, `K_part_q`, `D_eff_q_i`, `rf_q`, `rf_vasc_q` | Literature biomechanics priors, MRI elastography / diffusion-weighted MRI, and indirect fitting to tumor growth curves | Hard (difficult to measure directly inside a living patient) |
| **6. In-Vivo Immune, CAR-T, and CRS Parameters** | `alpha_imm`, `p_evade`, `alpha_CAR`, `A_imm`, `A_CAR`, `k_inf_i`, `mu_exh_0`, `mu_tumor_exh`, `c_ecm_CAR`, `c_pres_CAR`, `sigma_CRS`, `eta_toci`, `kap_irAE_org` | Partial lab co-culture assays (killing assays, flow cytometry for PD-L1 and CAR targets) combined with clinical immunology priors | Hard (immune trafficking and systemic CRS cannot be recreated fully in a dish) |
| **7. Numerical and Adaptive Grid Controls** | `dt`, `dt_sub`, `V_min_box`, `V_max_box`, `Het_split`, `Dissim_merge`, `w_comp`, `w_dens`, `w_conc`, `tol_loc_q` | Chosen by the modeler for numerical accuracy and compute speed (not biological unknowns) | Chosen directly (not fitted) |

### Summary of Practical Parameter Acquisition

- **From patient imaging and biopsies (Step 1 to 4):** Tumor shape, necrotic core location, initial cell density, clone proportions at biopsy points, well-perfused vs. poorly perfused zones (`Set_Nc`, `Set_Np`), initial ECM and debris fractions, and baseline blood counts (`W_u0`, `Dmg_org(0)`).
- **From parallel experiments on the patient's own cells:** Clone-specific division, death, damage, repair, senescence, and swelling curves across different single drugs, drug pairs, oxygen levels, and radiation doses. This is the core reason the model accepts a large parameter count: patient-derived organoids and high-throughput parallel assays can measure cellular drug responses directly for one patient.
- **Hardest to measure directly:** Live 3D tissue stiffness (`K_solid`, `K_fluid`), interstitial permeability (`kappa_fl_0`), in-vivo T-cell and CAR-T vascular entry rates (`k_inf_i`, `k_inf_CAR_i`), solid-tumor exhaustion rates inside hypoxic cores, and rare mutation probabilities (`mutation` Stage 2/3 tables). These will rely on literature-based Bayesian priors, parameter sharing across related states, sparsity rules (setting negligible interactions to `0`), and global sensitivity analysis to identify which parameters actually move clinical predictions.

---

## What Is Not Finished Yet (Planned Work)

This document defines the complete forward simulation model. The following six components are NOT finished yet and form the planned next phase of the project:

1. **Parameter estimation pipeline:** Designing the statistical fitting workflow to infer patient-specific parameters from multi-region biopsies, parallel ex-vivo drug assays, blood panels, and baseline scans, including structural and practical identifiability checks.
2. **Online updating after new clinical scans:** Building an observation model linking hidden 3D voxel states to coarse follow-up measurements (repeat MRI/CT scans, circulating tumor DNA, and blood counts), paired with a sequential Bayesian filter to update both hidden grid states and patient parameters as treatment progresses. This also includes recalibrating piecewise-constant perfusion maps (`Set_Nc`, `Set_Np`, `K_part_q`, `D_eff_q_i`) and updating tissue volumes (`VolCell_i`, `VolECM_i`, `VolFluid_i`, `VolDead_i`) whenever a new scan arrives.
3. **Optimization function for treatment schedules:** Formalizing the clinical objective function and stochastic control algorithm (for Goals 1, 2, and 4) to optimize drug doses, multi-drug timing, IV vs. intratumoral injection sites and weights (`w_inj_q,i`, `w_CAR_i`), radiotherapy fractionation (`d_rad_i`), rescue drug timing (`toci`, `dex`), and surgery/ablation timing subject to organ safety bounds (`W_u >= W_u_crit`, `Dmg_org <= Dmg_org_max`, `C_CRS_eff <= C_CRS_max`). The objective will account for stochastic risk (such as minimizing the probability of resistant-clone escape, not only average tumor size).
4. **Literature-based Bayesian priors for per-patient parameters:** Compiling realistic prior distributions from published oncology, PK/PD, Friberg myelosuppression, radiobiology, and immunology studies so hard-to-measure parameters stay well-behaved when patient data are limited, alongside formal parameter sharing and sparsity rules.
5. **A smaller reduced model for proofs and error bounds:** Constructing a stripped-down, mathematically tractable version of this framework (mean-field dynamics, fixed non-adaptive grid, small set of cell states, and fewer coupled ODEs) to prove stability, convergence, and formal error bounds rigorously.
6. **Error propagation from biopsy sampling and Imaging-Guided Co-kriging:** Writing out the explicit mathematical formulation of the compositional Imaging-Guided Co-kriging estimator at `t = 0`, comparing chord vs. radial biopsy designs, mathematically comparing the global scaling estimator (`N_est_cancer_global`) against the grid-summed estimator (`N_est_cancer_grid`), and quantifying how initial spatial sampling uncertainty propagates into final treatment predictions.

---

## Known Limits and Simplifications

Every mathematical model trades some realism for clarity and speed. The main known limits and deliberate simplifications in this draft are:

- **Localized solid mass scope only:** The model applies to a single, well-defined localized solid tumor mass and its surrounding healthy margin. It does not model blood cancers, distant metastatic spread to other organs, diffuse boundary-free tumors, or specialized blood-brain barrier transport needed for primary brain tumors.
- **Piecewise-constant blood vessel map between scans:** Real tumors grow new blood vessels (angiogenesis) and compress existing vessels continuously. Here, the perfusion split (`Set_Nc`, `Set_Np`), apparent distribution volumes (`AV_q`), and tissue diffusivities (`D_eff_q_i`) stay fixed between clinical scans (except for sudden vascular collapse during surgery or local ablation) and are recalibrated when new scans arrive.
- **Small-step single-jump and operator-splitting assumptions:** The Markov transition probabilities in Step 7 assume the time step `dt` is small enough (`HazTot_i * dt << 1`) that a cell makes at most one state-changing event per step. Running local Markov transitions before spatial migration (Step 12) assumes a cell rarely changes state and crosses a box face in the same step.
- **Quasi-static rates inside each step:** Organ-dependent clearance (`k_elim_q`), cellular drug binding (`k_bind_q`), endogenous production rates (`Prod_q`), mechanical crowding (`phi_crowd_i`), and fluid fluxes (`Q_fl_i_to_j`) are held constant across each single step `[t, t + dt]` using start-of-step values (and the previous step's death counts). This keeps the PK ODEs linear and breaks circular feedback loops, but requires small `dt` during rapid changes.
- **Simplified solid mechanics:** Solid mechanical pressure `P_solid_i` is modeled as an isotropic scalar function of packing fraction rather than a full 3D poroelastic stress-strain tensor (ignoring shear stress and anisotropic fiber direction). Both `VolECM_i` and `VolDead_i` are treated as stationary inside their boxes; in a completely dead core with zero live cells, elevated solid pressure relaxes only as macrophages or autolysis clear `VolDead_i`.
- **Linear uptake and metabolic conversion defaults:** Cellular binding (`k_bind_q * Amt_q`) and systemic parent-to-metabolite conversion (`frac_met * k_elim_r * Amt_r`) are written in linear first-order form, which holds below enzyme or receptor saturation. At high doses or receptor-saturating antibody levels (TMDD), saturable Michaelis-Menten terms must replace them as noted in Steps 9 and 17.
- **Lumped microenvironment signals and continuous immune pools:** Hundreds of real cellular secretions are compressed into three functional fields (`MMP`, `acid`, `lysis`). Macrophages, endogenous T cells, and CAR-T cells are modeled as continuous ODE counts rather than discrete integer stochastic agents, which is accurate at moderate-to-high immune counts but ignores single-cell randomness when only a few immune cells are present.
- **Volume accounting approximations during division and non-dividing state jumps:** Newly born daughter cells draw water fraction `f_water_div` from free interstitial fluid (if a rare division burst exceeds available free water, daughters start slightly smaller until fluid refills). Small volume jumps from non-dividing state changes between states with different `baseCellSize_s` are not yet separately coupled to fluid balance.
- **Black-box initialization and numerical stiffness:** Imaging-Guided Co-kriging at `t = 0` is left as a black box in this draft. In addition, refining octree boxes deeply tightens the explicit CFL time-step limit by 4x per refinement level, requiring small `dt` or mechanical/fluid sub-stepping (`dt_sub`).
- **Large parameter space:** As stated in the disclaimer at the top, fitting the full unreduced model requires dense patient-specific data and strong regularization or sensitivity-guided reduction before routine clinical deployment.

---

## Master Symbol Table

Every symbol below has ONE unique meaning across the entire document. Symbols are listed in alphabetical order (ignoring capitalization).

| Symbol | Meaning | Unit or Range |
| :--- | :--- | :--- |
| `A_CAR` | Maximum CAR-T-mediated cell death hazard rate | `>= 0` (1 / time) |
| `A_imm` | Maximum endogenous T-cell-mediated cell death hazard rate | `>= 0` (1 / time) |
| `Add_CAR_int_q,r` | 2-way chemo interaction parameter for CAR-T cell killing | real number |
| `Add_CAR_q` | Single-drug maximum chemo kill rate on active/exhausted CAR-T cells | `>= 0` (1 / time) |
| `Add_E_int_q,r` | 2-way chemo interaction parameter for endogenous T-cell lymphodepletion | real number |
| `Add_E_q` | Single-drug maximum chemo kill rate on endogenous T cells | `>= 0` (1 / time) |
| `Add_haz(s, e1, q)` | Maximum direct additive hazard rate of event `e1` from state `s` induced by substance `q` | `>= 0` (1 / time) |
| `Add_int(s, e1, q, r)` | 2-way additive interaction between substances `q` and `r` on `(s, e1)` | real number |
| `Add_Mac_int_q,r` | 2-way chemo interaction parameter for macrophage killing | real number |
| `Add_Mac_q` | Single-drug maximum chemo kill rate on macrophages | `>= 0` (1 / time) |
| `Add_mem_int_q,r` | 2-way chemo interaction parameter for memory CAR-T cell killing | real number |
| `Add_mem_q` | Single-drug maximum chemo kill rate on memory CAR-T cells | `>= 0` (1 / time) |
| `Ag_CAR_tot(t)` | Global CAR-target-weighted cancer cell burden across all active boxes | `>= 0` (cells) |
| `Ag_tot(t)` | Global immunogenic tumor antigen presentation rate driving T-cell priming | `>= 0` (antigen-cells / time) |
| `Ag_vac_sys(t)` | External systemic cancer vaccine antigen priming signal | `>= 0` (antigen-cells / time) |
| `alpha_CAR(s)` | CAR target antigen expression on cancer clone `clone(s)` or healthy `lineage(s)` | `[0, 1]` |
| `alpha_CAR_org` | Low healthy-organ expression level of the CAR target antigen | `[0, 1]` |
| `alpha_imm(clone)` | Endogenous immune visibility (antigenicity) of cancer clone (`0` for `Set_healthy`) | `>= 0` |
| `alpha_rad(s)` | Linear (single-track) prompt lethal radiation sensitivity of cell state `s` | `>= 0` (1 / Gy) |
| `alpha_rad_org` | Linear radiation damage sensitivity of slow organ `org` | `>= 0` (1 / Gy) |
| `alpha_rad_Pool` | Linear radiation kill sensitivity of local continuous immune pool `Pool` | `>= 0` (1 / Gy) |
| `alpha_rad_u` | Linear radiation kill sensitivity of Friberg stem cells in tissue `u` | `>= 0` (1 / Gy) |
| `alpha_swell_i` | Swelling cap factor in box `i` keeping `VolFluid_i >= VolFluid_min_i` | `[0, 1]` |
| `Amt_q(t, comp)` | Total amount (moles or mass) of substance `q` in PK compartment `comp` | `>= 0` |
| `Area_ij` | Fixed shared face area between neighboring grid boxes `i` and `j` | area `> 0` |
| `AV_q(comp)` | Apparent volume of distribution of substance `q` in PK compartment `comp` | volume `> 0` |
| `b` | Index of an individual biopsy sample (`1, 2, ..., n_biop`) | positive integer |
| `b_adj` | Fold-boost in local antigen presentation from an intratumoral vaccine adjuvant | `>= 0` |
| `b_apc` | Maximum fold-boost in antigen presentation provided by local macrophages | `>= 0` |
| `b_evade` | Strength with which tumor checkpoint evasion shields cancer cells from T-cell kill | `[0, 1]` |
| `b_mac_crs` | Macrophage amplification factor for CRS cytokine release | `>= 0` |
| `b_pdl1_CAR` | Strength with which tumor checkpoint evasion suppresses CAR-T killing | `[0, 1]` |
| `baseCellSize_s` | Baseline average individual cell volume of state `s` under reference conditions | volume `> 0` |
| `beta_deg_q` | Modulator sensitivity of ECM degradation to substance `q != MMP` | real number |
| `beta_fl_i` | Symmetric outgoing fluid flux limiter factor for box `i` | `[0, 1]` |
| `Beta_int(s, e1, q, r)` | 2-way multiplicative interaction (synergy > 0, antagonism < 0) between `q` and `r` | real number |
| `Beta_mult(s, e1, q)` | Multiplicative hazard sensitivity of `(s, e1)` to substance `q` | real number |
| `beta_rad(s)` | Quadratic (two-track) prompt lethal radiation sensitivity of cell state `s` | `>= 0` (1 / Gy^2) |
| `beta_rad_org` | Quadratic radiation damage sensitivity of slow organ `org` | `>= 0` (1 / Gy^2) |
| `beta_rad_Pool` | Quadratic radiation kill sensitivity of local continuous immune pool `Pool` | `>= 0` (1 / Gy^2) |
| `beta_rad_u` | Quadratic radiation kill sensitivity of Friberg stem cells in tissue `u` | `>= 0` (1 / Gy^2) |
| `beta_vol_s,q` | Cell swelling/shrinkage sensitivity of state `s` to substance `q` | real number |
| `Biop_b` | Recorded spatial and cellular data tuple for biopsy sample `b` | tuple |
| `Biop_data` | Full collection of all spatially tagged biopsy records at `t = 0` | set of tuples |
| `Birth_i,s(t2)` | Count of new daughter cells of state `s` born inside tuples in box `i` | integer `>= 0` |
| `c` | Central PK compartment (blood plasma, well-perfused organs, and `Set_Nc`) | compartment label |
| `c_acid_CAR` | Acidosis exhaustion amplification factor for CAR-T cells | `>= 0` |
| `c_acid_exh` | Acidosis exhaustion amplification factor for endogenous T cells | `>= 0` |
| `c_car_bbb_org` | CNS injury amplification when CAR-T cells cross a CRS-disrupted blood-brain barrier | `>= 0` |
| `C_CRS(t, c)` | Raw systemic inflammatory CRS cytokine concentration in blood `c` | concentration `>= 0` |
| `C_CRS_eff(t, c)` | Effective tissue-damaging CRS level after tocilizumab receptor blockade | concentration `>= 0` |
| `C_CRS_max` | Clinical safety ceiling on effective CRS level | concentration `> 0` |
| `c_ctla_org` | Single-agent anti-CTLA-4 autoimmune irAE injury weight on organ `org` | `>= 0` |
| `c_dual_org` | Dual anti-CTLA-4 + anti-PD-1 synergy weight for autoimmune irAE on organ `org` | `>= 0` |
| `c_ecm_adv` | Physical ECM pushing-resistance coefficient scaling `mu_adv_s` | `>= 0` |
| `c_ecm_CAR` | Physical ECM barrier hindrance coefficient for CAR-T entry and movement | `>= 0` |
| `c_ecm_mig_s` | Physical ECM hindrance coefficient slowing active crawling of state `s` | `>= 0` |
| `c_ecm_T` | Physical ECM barrier hindrance coefficient for endogenous T-cell entry and movement | `>= 0` |
| `C_homeo_q` | Clamped physiological blood concentration for Category 2 or Category 3 substance `q` | concentration `>= 0` |
| `c_hyp_CAR` | Hypoxia exhaustion amplification factor for CAR-T cells | `>= 0` |
| `c_hyp_exh` | Hypoxia exhaustion amplification factor for endogenous T cells | `>= 0` |
| `c_non` | Central PK compartment excluding the tumor | compartment label |
| `c_pd1_org` | Single-agent anti-PD-1/PD-L1 autoimmune irAE injury weight on organ `org` | `>= 0` |
| `c_perm` | Sensitivity of hydraulic fluid permeability to solid packing fraction | `>= 0` |
| `c_phag` | Maximum dead-cell volume cleared per macrophage per unit time | vol / (cell*time) `> 0` |
| `c_pres_CAR` | Fluid-pressure exclusion sensitivity blocking CAR-T extravasation from blood | `>= 0` (1 / pressure) |
| `C_q(t, comp)` | Concentration of substance `q` in compartment `comp` (`Amt_q / AV_q`) | concentration `>= 0` |
| `C_ref_q` | Reference concentration of substance `q` defining `baseCellSize_s` | concentration `>= 0` |
| `C_vec_i(t)` | Vector of all local substance concentrations in grid box `i` | vector `>= 0` |
| `CAR_nbr_flux_iA(t)` | Net conservative neighbor flux of active CAR-T cells into box `i` | cells / time |
| `CAR_nbr_flux_iX(t)` | Net conservative neighbor flux of exhausted CAR-T cells into box `i` | cells / time |
| `cellEffect_i,s(t)` | Log-scale substance effect on target cell volume of state `s` in box `i` | real number |
| `cellSize_CAR` | Average individual physical volume of a CAR-T cell | volume `> 0` |
| `cellSize_i,s(t)` | Current average individual physical volume of state `s` in box `i` | volume `> 0` |
| `cellSize_Mac` | Average individual physical volume of a macrophage | volume `> 0` |
| `cellSize_T` | Average individual physical volume of an endogenous T cell | volume `> 0` |
| `cellWaterShift_i(t)` | Net rate of water moving from free interstitial fluid into swelling cells | volume / time |
| `chi_CAR` | Chemotactic sensitivity of active CAR-T cells toward `h_lysis` | `>= 0` |
| `chi_mig_s,q` | Chemotactic crawling sensitivity of state `s` to substance `q` | real number |
| `chi_T` | Chemotactic sensitivity of active endogenous T cells toward `h_lysis` | `>= 0` |
| `clone` | Dominant cancer genetic mutation combination label | element of `Set_clones` |
| `comp_org` | PK compartment (`c` or `p_body`) driving toxicity in slow organ `org` | compartment label |
| `comp_u` | PK compartment (`c` or `p_body`) driving toxicity in Friberg tissue `u` | compartment label |
| `Conv_nbr_q(t, i)` | Upwind neighbor-to-neighbor convective solute flux of `q` into box `i` | amount / time |
| `Conv_vl_q(t, i)` | Upwind transvascular and lymphatic convective solute flux of `q` into box `i` | amount / time |
| `Count_i(s, s_next)` | Integer number of cells in box `i` jumping from `s` to `s_next` in `[t1, t2]` | integer `>= 0` |
| `D_CAR` | Active CAR-T cell tissue diffusivity | length^2 / time `>= 0` |
| `d_CAR_c0` | Natural turnover/death rate of circulating blood CAR-T cells | `> 0` (1 / time) |
| `d_CAR_chemo` | Chemo-induced killing rate of active/exhausted CAR-T cells | `>= 0` (1 / time) |
| `d_CAR_loc0` | Natural turnover/death rate of local active CAR-T cells | `> 0` (1 / time) |
| `D_CARX` | Exhausted CAR-T cell tissue diffusivity | length^2 / time `>= 0` |
| `d_CARX_loc0` | Natural turnover/death rate of local exhausted CAR-T cells | `> 0` (1 / time) |
| `d_comp_ij(t)` | Total Variation distance between cell-state proportions of neighbors `i` and `j` | `[0, 1]` |
| `d_conc_ij(t)` | Maximum weighted Hill-response difference between neighbors `i` and `j` | `[0, 1]` |
| `d_dens_ij(t)` | Physical volume-fraction dissimilarity between neighbors `i` and `j` | `[0, 1]` |
| `D_domain` | Full 3D simulated spatial domain (tumor plus healthy margin) | 3D region in `R^3` |
| `d_E0` | Natural turnover/death rate of systemic blood T cells | `> 0` (1 / time) |
| `d_E_chemo` | Chemo-induced lymphodepletion rate of endogenous T cells | `>= 0` (1 / time) |
| `d_E_loc0` | Natural turnover/death rate of local active T cells | `> 0` (1 / time) |
| `d_eff_i,s` | Oxygen- and state-scaled effective biological radiation dose in box `i` | Gy `>= 0` |
| `D_eff_q_i` | Effective diffusivity of substance `q` in box `i` | length^2 / time `> 0` |
| `D_eff_q_ij` | Harmonic-mean effective diffusivity of substance `q` across face `(i, j)` | length^2 / time `> 0` |
| `d_EX_loc0` | Natural turnover/death rate of local exhausted T cells | `> 0` (1 / time) |
| `d_ij` | Fixed center-to-center distance between neighboring boxes `i` and `j` | length `> 0` |
| `d_Mac0` | Natural turnover rate of macrophages | `> 0` (1 / time) |
| `d_Mac_chemo` | Chemo-induced death rate of macrophages | `>= 0` (1 / time) |
| `D_margin(0)` | Initial surrounding healthy-tissue buffer region at `t = 0` | 3D region in `R^3` |
| `d_mem_0` | Natural turnover rate of circulating central memory CAR-T cells | `> 0` (1 / time) |
| `d_mem_chemo` | Chemo-induced killing rate of memory CAR-T cells | `>= 0` (1 / time) |
| `d_min` | Smallest active octree box side length (governs CFL stability) | length `> 0` |
| `D_mot_s` | Active crawling motility coefficient of integer cell state `s` | length^2 / time `>= 0` |
| `d_rad_i` | Radiation dose delivered at `t_rad` to box `i` | Gy `>= 0` |
| `d_rad_org` | Equivalent radiation dose delivered at `t_rad` to slow organ `org` | Gy `>= 0` |
| `d_rad_u` | Equivalent radiation dose delivered at `t_rad` to Friberg tissue `u` | Gy `>= 0` |
| `D_T` | Active endogenous T-cell tissue diffusivity | length^2 / time `>= 0` |
| `D_tumor(0)` | Initial 3D tumor mass region segmented from imaging at `t = 0` | 3D region in `R^3` |
| `D_TX` | Exhausted endogenous T-cell tissue diffusivity | length^2 / time `>= 0` |
| `Death_out_i,s(t2)` | Count of state `s` cells lost to true death or replaced as dividing parents | integer `>= 0` |
| `deathWaterRate_i(t)` | Rate of intracellular water released into free fluid by dying cells | volume / time `>= 0` |
| `dh_q(t, i)` | Centered Hill shift `h_q(t, i) - h_ref_q` for multiplicative hazard modulation | `[-1, 1]` |
| `Dissim_ij(t)` | Weighted composite dissimilarity between neighbor boxes `i` and `j` | `[0, 1]` |
| `Dissim_merge` | Maximum pairwise dissimilarity allowed for 8-to-1 octree merging (`< Het_split`) | `(0, 1)` |
| `DivParent_i,s(t2)` | Count of state `s` parent cells that divided in box `i` during `[t1, t2]` | integer `>= 0` |
| `dmg_DNA` | Discrete DNA damage level | integer `0..max_DNA` |
| `Dmg_org(t)` | Current functional damage index of slow organ `org` | `>= 0` |
| `Dmg_org_max` | Clinical failure ceiling on damage index of slow organ `org` | `> 0` |
| `dmg_phys` | Discrete physical/membrane damage level | integer `0..max_phys` |
| `Dose_CAR_loc` | Instantaneous intratumoral CAR-T bolus dose | cells `>= 0` |
| `Dose_CAR_sys` | Instantaneous IV CAR-T bolus dose | cells `>= 0` |
| `Dose_q` | Total amount of substance `q` delivered in an instantaneous local bolus | amount `>= 0` |
| `dt` | Outer discrete simulation time step | time `> 0` |
| `dt_sub` | Mechanical/fluid sub-step size | time `> 0` |
| `dV_avail_i` | Free fluid available above floor for cell swelling in box `i` | volume `>= 0` |
| `dV_fluid_pre_i` | Pre-mitosis/swelling free fluid available above `VolFluid_min_i` in box `i` | volume `>= 0` |
| `dV_mitosis_raw_i` | Raw net new cellular volume created by division in box `i` | volume `>= 0` |
| `dV_mitosis_water_i` | Capped mitotic water volume drawn from free fluid in box `i` | volume `>= 0` |
| `e1` | Stage 1 macro-event label | discrete label |
| `e2` | Stage 2 conditional outcome label | discrete label |
| `E_c(t)` | Systemic tumor-reactive endogenous T-cell pool in blood | cells `>= 0` |
| `E_c0` | Healthy baseline systemic endogenous T-cell pool in blood | cells `> 0` |
| `E_CAR_c(t)` | Circulating effector CAR-T cell pool in blood | cells `>= 0` |
| `E_CAR_iA(t)` | Local active CAR-T cell count inside box `i` | cells `>= 0` |
| `E_CAR_iX(t)` | Local exhausted CAR-T cell count inside box `i` | cells `>= 0` |
| `E_CAR_mem(t)` | Circulating central memory CAR-T cell pool in blood | cells `>= 0` |
| `E_crs_u` | Maximum CRS-driven bone-marrow suppression weight on Friberg lineage `u` | `[0, 1]` |
| `E_iA(t)` | Local active endogenous T-cell count inside box `i` | cells `>= 0` |
| `E_inhib_u(t)` | Fractional stem-cell division inhibition in Friberg tissue `u` | `[0, 1]` |
| `E_iX(t)` | Local exhausted endogenous T-cell count inside box `i` | cells `>= 0` |
| `E_kill_u(t)` | Direct cytotoxic stem-cell kill rate in Friberg tissue `u` | `>= 0` (1 / time) |
| `E_s_target(s)` | Expected number of `s_target` cells produced by one cell starting in `s` | `[0, 2]` |
| `EC50_crs` | Half-maximal concentration for effective CRS severity | concentration `> 0` |
| `EC50_org_q` | Half-maximal concentration for substance `q` injury in organ `org` | concentration `> 0` |
| `EC50_q` | Half-maximal effective concentration of substance `q` | concentration `> 0` |
| `ECMamt_i(t)` | Dry ECM mass in box `i` | mass `>= 0` |
| `ECMdegCoeff_i(t)` | Effective ECM degradation rate in box `i` | `>= 0` (1 / time) |
| `ecmProd_s` | Per-cell dry ECM synthesis rate of state `s` | mass / (cell*time) `>= 0` |
| `ECMspecVol_i` | Hydrated physical volume per unit dry ECM mass in box `i` | volume / mass `> 0` |
| `ECMsynth_i(t)` | Total dry ECM synthesis rate in box `i` | mass / time `>= 0` |
| `Efflux_CAR_i(t)` | Exit flux of local active CAR-T cells from box `i` back to blood | cells / time `>= 0` |
| `Efflux_T_i(t)` | Exit flux of local active endogenous T cells from box `i` back to blood | cells / time `>= 0` |
| `Emax_in_int_u,q,r` | 2-way synergy/antagonism stem-cell inhibition interaction in Friberg tissue `u` | real number |
| `Emax_in_u,q` | Single-drug stem-cell division inhibition weight in Friberg tissue `u` | `[0, 1]` |
| `Emax_kl_int_u,q,r` | 2-way synergy/antagonism direct stem-cell kill interaction in Friberg tissue `u` | real number |
| `Emax_kl_u,q` | Single-drug direct stem-cell kill rate in Friberg tissue `u` | `>= 0` (1 / time) |
| `Eng_CAR_tot(t)` | Global macrophage-amplified CAR-T target engagement signal | `>= 0` (cells) |
| `eps_T` | Scale-invariant cell-density floor preventing division by zero | cells / volume `> 0` |
| `eps_u` | Mature-count floor preventing division by zero in Friberg rebound | `> 0` |
| `eta_CAR_inf` | Maximum fold-increase in CAR-T blood recruitment from `h_lysis` | `>= 0` |
| `eta_CTLA4_loc` | Local anti-CTLA-4 checkpoint blockade efficiency on endogenous T cells | `[0, 1]` |
| `eta_dex_CAR` | Corticosteroid (`dex`) suppression efficiency on CAR-T expansion | `[0, 1]` |
| `eta_dex_crs` | Corticosteroid (`dex`) suppression efficiency on systemic CRS production | `[0, 1]` |
| `eta_dex_irAE` | Corticosteroid (`dex`) suppression efficiency on autoimmune irAEs | `[0, 1]` |
| `eta_dex_T` | Corticosteroid (`dex`) suppression efficiency on endogenous T-cell proliferation | `[0, 1]` |
| `eta_Mac` | Maximum fold-increase in macrophage recruitment from `phi_dead_i` | `>= 0` |
| `eta_Mac_lys` | Maximum fold-increase in macrophage recruitment from `h_lysis` | `>= 0` |
| `eta_PD1` | Local anti-PD-1 checkpoint blockade efficiency on endogenous T cells | `[0, 1]` |
| `eta_PD1_CAR` | Local anti-PD-1 checkpoint blockade efficiency on CAR-T cells | `[0, 1]` |
| `eta_T` | Maximum fold-increase in endogenous T-cell blood recruitment from `h_lysis` | `>= 0` |
| `eta_toci` | Maximum IL-6R blockade efficiency of tocilizumab against CRS | `[0, 1]` |
| `f_bar_i(t)` | Solid-tumor physical barrier factor (ECM and pressure) on CAR-T entry | `(0, 1]` |
| `f_int_i` | Fraction of box `i` physically excised (surgery) or killed (ablation) at `t_int` | `[0, 1]` |
| `F_mig_i_to_j,s(t)` | Integer count of state `s` cells migrating from box `i` to neighbor `j` | integer `>= 0` |
| `F_mig_out_i,s(t)` | Total integer count of state `s` cells leaving box `i` | integer `>= 0` |
| `f_niche(t)` | Shared systemic lymphoid homeostatic niche factor for T and CAR-T expansion | `[0, 1]` |
| `f_water_div` | Water fraction of newly created divided cell volume drawn from free fluid | `(0, 1]` |
| `frac_loc(r -> q, h_O2)` | Local tumor prodrug conversion fraction from parent `r` to metabolite `q` | `[0, 1]` |
| `frac_met(r -> q)` | Systemic parent-to-metabolite conversion fraction from eliminated `r` to `q` | `[0, 1]` |
| `g_CTLA4` | Systemic anti-CTLA-4 T-cell priming expansion boost | `>= 0` |
| `g_hyp_acid_s` | Hypoxic glycolysis (Pasteur effect) acid amplification factor for state `s` | `>= 0` |
| `G_i(t)` | Complete spatial agent state tuple of grid box `i` at time `t` | tuple |
| `g_IL2_c` | Systemic IL-2 T-cell priming expansion boost | `>= 0` |
| `g_IL2_CAR` | Local IL-2 fold-boost to intratumoral CAR-T proliferation | `>= 0` |
| `g_rec_IL2` | Local IL-2 fold-boost to endogenous T-cell exhaustion recovery | `>= 0` |
| `g_rec_IL2_CAR` | Local IL-2 fold-boost to CAR-T exhaustion recovery | `>= 0` |
| `g_rec_PD1` | Local anti-PD-1 fold-boost to endogenous T-cell exhaustion recovery | `>= 0` |
| `g_rec_PD1_CAR` | Local anti-PD-1 fold-boost to CAR-T exhaustion recovery | `>= 0` |
| `gamma_debris(s, mode)` | Fraction of pre-death cell volume retained as solid debris on death via `mode` | `(0, 1]` |
| `gamma_p` | Solid mechanical pressure steepness exponent | `>= 1` |
| `gamma_u` | Friberg bone-marrow/tissue homeostatic rebound exponent | `> 0` |
| `grad_u_i` | Estimated 3D spatial gradient of field `u` at box center `x_box_i` | vector in `R^3` |
| `h_add_q(t, i)` | Non-negative additive substance drive (`0` at healthy drug-free baseline) | `[0, 1]` |
| `h_CAR(t, i)` | Ratio-dependent Hill killing response for CAR-T cells in box `i` | `[0, 1]` |
| `h_CRS_eff(t)` | Effective CRS severity Hill signal after tocilizumab blockade | `[0, 1]` |
| `h_imm(t, i)` | Ratio-dependent Hill killing response for endogenous T cells in box `i` | `[0, 1]` |
| `h_org_q(t)` | Organ-specific Hill response of substance `q` for organ `org` | `[0, 1]` |
| `h_q(t, i)` | Box-local saturating Hill response of substance `q` in box `i` | `[0, 1]` |
| `h_ref_q` | Physiological healthy-baseline Hill response of substance `q` | `[0, 1]` |
| `h_u,q` | Tissue-specific Hill response of substance `q` for Friberg tissue `u` | `[0, 1]` |
| `haz0(s, e1)` | Baseline natural hazard rate of `(s, e1)` under healthy drug-free conditions | `>= 0` (1 / time) |
| `haz1_chem_i` | Chemical-only Stage 1 hazard rate before crowding and immune hooks | `>= 0` (1 / time) |
| `haz1_i` | Effective Stage 1 hazard rate including crowding and immune killing | `>= 0` (1 / time) |
| `haz_cyc_sub_i` | Individual cell-cycle branch sub-hazard rate inside `cycle_change` | `>= 0` (1 / time) |
| `haz_death_CAR_i` | Additive Stage 1 death hazard from local active CAR-T killing | `>= 0` (1 / time) |
| `haz_death_Tcell_i` | Additive Stage 1 death hazard from local active endogenous T-cell killing | `>= 0` (1 / time) |
| `HazTot_i(s, t)` | Total Stage 1 exit hazard rate from live state `s` in box `i` | `>= 0` (1 / time) |
| `Het_i(t)` | Local maximum heterogeneity score across neighbors of box `i` | `[0, 1]` |
| `Het_split` | Heterogeneity threshold triggering a 1-to-8 octree split | `(0, 1)` |
| `hill_crs` | Hill steepness exponent for effective CRS severity | `> 0` |
| `hill_org_q` | Hill steepness exponent for substance `q` injury in organ `org` | `> 0` |
| `hill_q` | Hill steepness exponent for substance `q` | `> 0` |
| `i` | Active 3D spatial grid box index | positive integer |
| `Img_i` | Vector of baseline MRI/CT imaging covariates (perfusion, density) in box `i` | real vector |
| `In_i,s(t2)` | Count of cells transitioning into live state `s` from other live states (no birth) | integer `>= 0` |
| `Ind_i(s, c_idx)` | One-hot transition indicator vector for individual cell `c_idx` in state `s` | binary vector |
| `Influx_CAR_i(t)` | Blood-to-box extravasation flux of CAR-T cells into box `i` | cells / time `>= 0` |
| `Influx_T_i(t)` | Blood-to-box extravasation flux of endogenous T cells into box `i` | cells / time `>= 0` |
| `j` | Neighboring active 3D spatial grid box index | positive integer |
| `J_CAR_A_i_to_j` | Directed face flux of active CAR-T cells from box `i` to neighbor `j` | cells / time `>= 0` |
| `J_CAR_X_i_to_j` | Directed face flux of exhausted CAR-T cells from box `i` to neighbor `j` | cells / time `>= 0` |
| `J_rad_i,s,jump_r` | Integer count of surviving state `s` cells jumping `jump_r` DNA-damage levels at `t_rad` | integer `>= 0` |
| `J_TA_i_to_j` | Directed face flux of active endogenous T cells from box `i` to neighbor `j` | cells / time `>= 0` |
| `J_TX_i_to_j` | Directed face flux of exhausted endogenous T cells from box `i` to neighbor `j` | cells / time `>= 0` |
| `jump_max` | Maximum remaining upward DNA-damage headroom (`max_DNA - dmg_DNA(s)`) | integer `>= 0` |
| `jump_r` | Discrete upward `dmg_DNA` jump size at radiation fraction `t_rad` | integer `0..jump_max` |
| `k_act_r(i)` | Local tumor prodrug activation rate constant of parent drug `r` in box `i` | `>= 0` (1 / time) |
| `K_ag` | Half-maximal global antigen presentation rate for T-cell priming | antigen-cells / time `> 0` |
| `K_apc` | Half-maximal macrophage density for antigen-presentation boost | cells / volume `> 0` |
| `k_auto_i` | Passive non-macrophage dead-debris autolysis rate in box `i` | `>= 0` (1 / time) |
| `K_bbb_org` | Half-maximal circulating CAR-T pool for blood-brain barrier injury amplification | cells `> 0` |
| `k_bind_q(comp)` | Local cellular binding/consumption rate constant of substance `q` | `>= 0` (1 / time) |
| `k_circ_u` | Mature functional cell clearance rate in Friberg tissue `u` | `> 0` (1 / time) |
| `k_clear_CRS` | Natural blood plasma clearance rate of CRS inflammatory cytokines | `> 0` (1 / time) |
| `k_clear_i(t)` | Total dead-debris clearance rate (`k_auto_i + k_phag_i(t)`) in box `i` | `>= 0` (1 / time) |
| `k_decay_q` | Natural chemical/enzymatic inactivation rate constant of substance `q` | `>= 0` (1 / time) |
| `k_deg_0` | Baseline spontaneous ECM turnover/degradation rate | `>= 0` (1 / time) |
| `k_deg_max` | Maximum MMP-driven ECM degradation rate | `>= 0` (1 / time) |
| `k_diff_q(comp1, comp2)` | First-order shared-face diffusive PK transfer rate constant (and `p_body <-> c` rate) | `>= 0` (1 / time) |
| `k_eff_CAR_i` | Local tissue-to-blood exit rate of active CAR-T cells in box `i` | `>= 0` (1 / time) |
| `k_eff_i` | Local tissue-to-blood exit rate of active endogenous T cells in box `i` | `>= 0` (1 / time) |
| `k_elim_q(t)` | Effective organ-dependent central elimination rate of dynamic substance `q` | `> 0` (1 / time) |
| `k_elim_q0` | Healthy-baseline central elimination rate of dynamic substance `q` | `> 0` (1 / time) |
| `k_elim_q_min` | Strict positive floor on central elimination rate of dynamic substance `q` | `> 0` (1 / time) |
| `K_eng` | Half-maximal CAR-target cancer cell density for CRS engagement | cells / volume `> 0` |
| `K_exh_CAR` | Half-maximal CAR-target cancer cell density for chronic antigen exhaustion | cells / volume `> 0` |
| `K_fluid` | Effective bulk interstitial fluid stiffness | pressure `> 0` |
| `k_inf_CAR_i` | Local blood-to-tissue extravasation rate of CAR-T cells per unit volume | `>= 0` (1 / (time*vol)) |
| `k_inf_i` | Local blood-to-tissue extravasation rate of endogenous T cells per unit volume | `>= 0` (1 / (time*vol)) |
| `K_mac_crs` | Half-maximal macrophage density for CRS IL-6 amplification | cells / volume `> 0` |
| `K_off_org` | Half-maximal circulating CAR-T pool for off-tumor healthy organ injury | cells `> 0` |
| `K_part_q(i)` | Tissue-to-plasma partition coefficient of substance `q` in box `i` | `> 0` |
| `k_phag_i(t)` | Saturable macrophage phagocytic debris clearance rate in box `i` | `>= 0` (1 / time) |
| `K_prolif_CAR` | Half-maximal CAR-target cancer cell density for local CAR-T proliferation | cells / volume `> 0` |
| `K_react` | Half-maximal global CAR-target tumor burden for memory CAR-T reactivation | cells `> 0` |
| `k_rep_org` | Natural organ repair/regeneration rate of slow organ `org` | `>= 0` (1 / time) |
| `K_solid` | Effective solid tissue elastic stiffness | pressure `> 0` |
| `k_to_mem` | Differentiation rate of circulating effector CAR-T into central memory CAR-T | `>= 0` (1 / time) |
| `k_tr_u` | Stem-cell maturation transit rate in Friberg tissue `u` | `> 0` (1 / time) |
| `k_vasc_q(i)` | Direct capillary blood-to-box exchange rate constant for substance `q` in box `i` | `>= 0` (1 / time) |
| `K_vol_s,q` | Half-maximal concentration for substance `q` swelling/shrinkage effect on state `s` | concentration `> 0` |
| `kap_crs_org` | CRS-driven organ injury rate coefficient for slow organ `org` | `>= 0` (1 / time) |
| `kap_irAE_org` | Autoimmune irAE organ injury rate coefficient for slow organ `org` | `>= 0` (1 / time) |
| `kap_off_org` | CAR-T on-target off-tumor injury rate coefficient for slow organ `org` | `>= 0` (1 / time) |
| `kap_org_int_q,r` | 2-way chemo organ-toxicity interaction parameter for slow organ `org` | real number |
| `kap_org_q` | Single-drug chemo injury rate coefficient for substance `q` in slow organ `org` | `>= 0` (1 / time) |
| `kap_rad_org` | Radiation damage scaling coefficient for slow organ `org` | `>= 0` |
| `kappa_fl_0` | Baseline hydraulic fluid permeability of unobstructed tissue | len^2 / (pres*time) `> 0` |
| `kappa_fl_i(t)` | Local packing-dependent hydraulic fluid permeability in box `i` | len^2 / (pres*time) `> 0` |
| `kappa_fl_ij(t)` | Harmonic-mean hydraulic fluid permeability across shared face `(i, j)` | len^2 / (pres*time) `> 0` |
| `L_lymph_i` | Lymphatic hydraulic drainage conductance per unit volume in box `i` | `>= 0` (1 / (pres*time)) |
| `L_niche_max` | Shared systemic lymphoid carrying capacity for circulating T + CAR-T pools | cells `> 0` |
| `L_total_c(t)` | Total circulating lymphocyte pool (`E_c + E_CAR_c + E_CAR_mem`) | cells `>= 0` |
| `L_vasc_i` | Vascular hydraulic filtration conductance per unit volume in box `i` | `>= 0` (1 / (pres*time)) |
| `lam_dna1(s)` | Linear (single-track) sub-lethal radiation DNA-break rate for state `s` | `>= 0` (1 / Gy) |
| `lam_dna2(s)` | Quadratic (two-track) sub-lethal radiation DNA-break rate for state `s` | `>= 0` (1 / Gy^2) |
| `lineage` | Resident non-cancer healthy cell lineage label | element of `Set_lineages` |
| `m` | Child sub-box index (`1..8`) during 1-to-8 split or 8-to-1 merge | `1, 2, ..., 8` |
| `m_crowd(s)` | Mechanical crowding steepness exponent for cell-cycle entry and reproduction of state `s` | `> 0` |
| `m_crowd_imm` | Mechanical crowding steepness exponent for local immune proliferation | `> 0` |
| `m_mig` | Neighbor crowding steepness exponent for active cell crawling | `> 0` |
| `m_tr_u` | Number of maturation transit compartments in Friberg tissue `u` | integer `>= 1` |
| `Mac_i(t)` | Continuous active macrophage count inside box `i` | cells `>= 0` |
| `mat` | Discrete cellular maturity level (`0` = stem-like, `max_mat` = terminally mature) | integer `0..max_mat` |
| `max_DNA` | Maximum discrete DNA damage level | positive integer |
| `max_mat` | Maximum discrete cellular maturity level | integer `>= 0` |
| `max_phys` | Maximum discrete physical/membrane damage level | positive integer |
| `MetabIn_q(t)` | Systemic metabolic production rate of active/toxic metabolite `q` in blood `c` | amount / time `>= 0` |
| `mitosisWaterRate_i(t)` | Rate of free interstitial water drawn by newly divided cells in box `i` | volume / time `>= 0` |
| `mode` | Cell death pathway label (`apoptosis`, `necrosis`, `ablation_necrosis`, `rad_death`, `immune_lysis`) | discrete label |
| `mu_adv_s` | Solid-pressure mechanical pushing mobility of integer cell state `s` | len^2 / (pres*time) `>= 0` |
| `mu_ag_exh` | Chronic antigen-overstimulation exhaustion rate of local CAR-T cells | `>= 0` (1 / time) |
| `mu_CAR_adv` | Solid-pressure mechanical pushing mobility of CAR-T cells | len^2 / (pres*time) `>= 0` |
| `mu_dna_i,s` | Expected sub-lethal `dmg_DNA` jump intensity at radiation fraction `t_rad` | `>= 0` |
| `mu_exh_0` | Baseline endogenous T-cell exhaustion rate in tissue | `>= 0` (1 / time) |
| `mu_exh_CAR_i` | Effective local exhaustion rate of active CAR-T cells in box `i` | `>= 0` (1 / time) |
| `mu_exh_i` | Effective local exhaustion rate of active endogenous T cells in box `i` | `>= 0` (1 / time) |
| `mu_pdl1_CAR` | Tumor PD-L1 checkpoint-driven exhaustion rate on CAR-T cells | `>= 0` (1 / time) |
| `mu_rec_0` | Baseline exhaustion recovery rate of endogenous T cells | `>= 0` (1 / time) |
| `mu_rec_CAR0` | Baseline exhaustion recovery rate of CAR-T cells | `>= 0` (1 / time) |
| `mu_rec_CAR_i` | Effective local exhaustion reinvigoration rate of CAR-T cells in box `i` | `>= 0` (1 / time) |
| `mu_rec_i` | Effective local exhaustion reinvigoration rate of endogenous T cells in box `i` | `>= 0` (1 / time) |
| `mu_tonic_CAR` | Spontaneous tonic-signaling exhaustion rate of CAR-T cells | `>= 0` (1 / time) |
| `mu_tumor_exh` | Maximum tumor checkpoint-driven exhaustion rate on endogenous T cells | `>= 0` (1 / time) |
| `N_b,s` | Live cell count of state `s` measured in biopsy sample `b` | integer `>= 0` |
| `n_biop` | Total number of initial biopsies collected at `t = 0` | positive integer |
| `N_biop_all` | Total live cells (cancer plus non-cancer) counted across all biopsies | integer `>= 0` |
| `N_biop_cancer` | Total live cancer cells counted across all biopsies | integer `>= 0` |
| `N_cancer_i(t)` | Total integer live cancer cell count in box `i` at time `t` | integer `>= 0` |
| `N_CAR_pos_i(t)` | Local CAR-target-weighted cancer cell count in box `i` | `>= 0` |
| `N_CAR_target_all_i(t)` | Total cancer plus CAR-target-expressing healthy cells in box `i` (denominator of `r_CAR_i`) | integer `>= 0` |
| `N_est_all_global` | Global-scaling initial estimate of total live cells in the tumor | `>= 0` |
| `N_est_all_grid` | Grid-summed initial estimate of total live cells in the tumor | `>= 0` |
| `N_est_cancer_global` | Global-scaling initial estimate of total cancer cells in the tumor | `>= 0` |
| `N_est_cancer_grid` | Grid-summed initial estimate of total cancer cells in the tumor | `>= 0` |
| `N_healthy_i(t)` | Total integer live resident healthy cell count in box `i` at time `t` | integer `>= 0` |
| `N_i,clone(t)` | Total live cancer cells belonging to genetic clone `clone` in box `i` | integer `>= 0` |
| `N_i,s(t)` | Integer count of live cells in state `s` inside box `i` at time `t` | integer `>= 0` |
| `N_i,s_local(t2)` | Count of state `s` cells in box `i` after local Markov step and before migration | integer `>= 0` |
| `N_i,s_surv` | Surviving integer count of state `s` cells after prompt radiation kill at `t_rad` | integer `>= 0` |
| `n_sub` | Number of mechanical/fluid sub-steps per outer time step `dt` | integer `>= 1` |
| `N_tot_i(t)` | Total integer live cell count (cancer plus resident healthy) in box `i` | integer `>= 0` |
| `N_vec_i(t)` | Vector of integer live cell counts across all states in box `i` | vector of integers `>= 0` |
| `Nbr_i(t)` | Set of active leaf grid boxes sharing a face with box `i` | subset of `Set_grid_active(t)` |
| `netFluidEx_i(t)` | Conservative net interstitial fluid volume exchange rate into box `i` | volume / time |
| `OER_factor_i` | Local oxygen enhancement factor scaling effective radiation dose in box `i` | `(0, 1]` |
| `OER_max` | Maximum Oxygen Enhancement Ratio (typically `2.5` to `3.0`) | `> 1` |
| `Omega_i` | Fixed 3D cuboidal spatial boundary of box `i` | 3D box |
| `omega_ref_q` | AMR refinement importance weight for substance `q` | `[0, 1]` |
| `org` | Slow or non-dividing healthy organ index (`heart, kidney, liver, nerves, lung, gut, neuro`) | organ label |
| `Out_i,s(t2)` | Count of cells transitioning out of live state `s` to other live states (no death/birth) | integer `>= 0` |
| `P` | Parent box index formed by an 8-to-1 octree merge | grid index |
| `P_0` | Baseline homeostatic interstitial fluid pressure | pressure |
| `p_acid_s` | Baseline per-cell aerobic acid secretion rate of state `s` | amount / (cell*time) `>= 0` |
| `p_body` | Non-tumor peripheral body PK compartment | compartment label |
| `P_cap_eff` | Effective transvascular capillary driving pressure (hydrostatic minus oncotic) | pressure |
| `p_car` | Hill steepness exponent for CAR-T ratio-dependent killing | `> 0` |
| `p_evade(clone)` | Immune-evasion / checkpoint expression strength of cancer clone | `[0, 1]` |
| `P_fluid_i(t)` | Local interstitial fluid pressure inside box `i` | pressure |
| `p_imm` | Hill steepness exponent for endogenous T-cell ratio-dependent killing | `> 0` |
| `p_init_i,s` | Interpolated initial fraction of live cells in state `s` inside box `i` at `t = 0` | `[0, 1]` |
| `p_jump_i,s(jump_r)` | Truncated-Poisson probability of jumping `jump_r` DNA-damage levels at `t_rad` | `[0, 1]` |
| `p_lethal_i,s` | Linear-Quadratic prompt lethal radiation kill probability at `t_rad` | `[0, 1]` |
| `P_lymph` | One-way lymphatic drainage valve pressure threshold | pressure |
| `p_mig_i,s(t)` | Total out-migration exit probability of state `s` from box `i` in `[t, t + dt]` | `[0, 1]` |
| `p_mig_ij,s(t)` | Conditional probability that a migrating state `s` cell picks neighbor `j` | `[0, 1]` |
| `p_mmp_Mac` | Per-macrophage MMP enzyme secretion rate | amount / (cell*time) `>= 0` |
| `p_mmp_s` | Per-cell MMP enzyme secretion rate of live state `s` | amount / (cell*time) `>= 0` |
| `P_solid_i(t)` | Local solid mechanical compressive pressure inside box `i` | pressure `>= 0` |
| `Perfusion_scan(x)` | Blood perfusion intensity at 3D point `x` from baseline MRI/CT scan | `>= 0` |
| `phase` | Discrete cell-cycle phase (`G0`, `G1`, `S`, `G2M`, `sen`) | discrete label |
| `phi_0` | Stress-free solid packing threshold for solid mechanical pressure | `[0, phi_max_i)` |
| `phi_crowd_i(s, t)` | Mechanical contact-inhibition crowding factor for integer cell state `s` | `[0, 1]` |
| `phi_crowd_imm_i(t)` | Mechanical contact-inhibition crowding factor for local immune proliferation | `[0, 1]` |
| `phi_dead_i(t)` | Local dead-debris volume fraction (`VolDead_i / V_geom_i`) in box `i` | `>= 0` |
| `phi_ecm_i(t)` | Local ECM volume fraction (`VolECM_i / V_geom_i`) in box `i` | `>= 0` |
| `phi_ecm_ij(t)` | Average ECM volume fraction across shared face `(i, j)` | `>= 0` |
| `phi_evade_i(t)` | Tumor-weighted local immune-evasion level in box `i` | `[0, 1]` |
| `phi_m50` | Half-saturation dead-debris volume fraction for macrophage phagocytosis | `> 0` |
| `phi_max_i` | Maximum physical solid packing fraction ceiling in box `i` | `(0, 1]` |
| `phi_rec_Mac` | Half-maximal dead-debris volume fraction for macrophage recruitment | `> 0` |
| `phi_solid_i(t)` | Local solid volume fraction (`(V_phys_i - VolFluid_i) / V_geom_i`) in box `i` | `>= 0` |
| `Prob1_i` | Stage 1 conditional Markov macro-event probability in box `i` | `[0, 1]` |
| `Prob2_i` | Stage 2 conditional Markov intermediate-outcome probability in box `i` | `[0, 1]` |
| `Prob3_i` | Stage 3 conditional Markov post-mutation/division damage probability in box `i` | `[0, 1]` |
| `Prod_q(t, i)` | Local production/release rate of Category 3 substance `q` in box `i` | amount / time `>= 0` |
| `Prolif_CAR_i(t)` | Local antigen-driven proliferation rate of active CAR-T cells in box `i` | cells / time `>= 0` |
| `Prolif_T_i(t)` | Local IL-2-driven proliferation rate of active endogenous T cells in box `i` | cells / time `>= 0` |
| `psi_kidney_q` | Renal elimination sensitivity fraction for dynamic substance `q` | `[0, 1]` |
| `psi_lim_i` | Scalar slope limiter for monotone sub-grid reconstruction during 1-to-8 split | `[0, 1]` |
| `psi_liver_q` | Hepatic elimination sensitivity fraction for dynamic substance `q` | `[0, 1]` |
| `q` | Primary modeled substance index (`q in Set_sub`) | substance label |
| `Q_fl_i_to_j` | Outflow-limited directed Darcy fluid flux from box `i` to neighbor `j` | volume / time `>= 0` |
| `Q_inj_i(t)` | External physical liquid volume injection rate into box `i` (drug or CAR-T carrier) | volume / time `>= 0` |
| `Q_lymph_eff_i` | Outflow-limited one-way lymphatic fluid drainage rate from box `i` | volume / time `>= 0` |
| `Q_lymph_i(t)` | Raw one-way lymphatic fluid drainage rate from box `i` | volume / time `>= 0` |
| `Q_out_raw_i` | Total raw outgoing fluid flux leaving box `i` across all channels | volume / time `>= 0` |
| `Q_raw_i_to_j` | Raw unlimited directed Darcy fluid flux from box `i` to neighbor `j` | volume / time `>= 0` |
| `Q_vasc_eff_i` | Outflow-limited net transvascular fluid filtration rate into box `i` | volume / time |
| `Q_vasc_i(t)` | Raw net transvascular Starling fluid filtration rate into box `i` | volume / time |
| `Q_vasc_in_i` | Non-negative raw transvascular fluid inflow rate into box `i` | volume / time `>= 0` |
| `Q_vasc_out_i` | Non-negative raw transvascular fluid reabsorption outflow rate from box `i` | volume / time `>= 0` |
| `r` | Secondary modeled substance index for pairwise interactions (`r in Set_sub`) | substance label |
| `r50_car` | Half-maximal CAR-T effector-to-target ratio for killing | `> 0` |
| `r50_imm` | Half-maximal endogenous T-cell effector-to-target ratio for killing | `> 0` |
| `R_CAR` | Total CAR-T delivery rate (IV plus intratumoral) | cells / time `>= 0` |
| `r_CAR_i(t)` | Local active CAR-T effector-to-target ratio in box `i` | `>= 0` |
| `R_CAR_inj` | Direct intratumoral CAR-T injection rate into box `i` | cells / time `>= 0` |
| `R_CAR_loc` | Total local intratumoral CAR-T injection rate across all depot boxes | cells / time `>= 0` |
| `R_CAR_sys` | Systemic IV CAR-T infusion rate into blood pool `E_CAR_c` | cells / time `>= 0` |
| `r_crawl_ij,s` | Active crawling out-migration rate of state `s` from box `i` to neighbor `j` | `>= 0` (1 / time) |
| `r_homeo_CAR` | Homeostatic blood expansion rate of circulating effector CAR-T cells | `>= 0` (1 / time) |
| `r_homeo_mem` | Homeostatic blood expansion rate of circulating central memory CAR-T cells | `>= 0` (1 / time) |
| `r_imm_i(t)` | Local active endogenous T-cell effector-to-target ratio in box `i` | `>= 0` |
| `R_mig_i,s` | Summed out-migration rate of state `s` across all faces of box `i` | `>= 0` (1 / time) |
| `r_mig_ij,s` | Total out-migration rate (`r_crawl_ij,s + r_push_ij,s`) from box `i` to neighbor `j` | `>= 0` (1 / time) |
| `r_push_ij,s` | Solid-pressure pushing out-migration rate of state `s` from box `i` to neighbor `j` | `>= 0` (1 / time) |
| `R_q` | Total administration rate of substance `q` (IV plus intratumoral) | amount / time `>= 0` |
| `R_q_inj` | Direct intratumoral injection rate of substance `q` into box `i` | amount / time `>= 0` |
| `R_q_loc` | Total local intratumoral injection rate of substance `q` across all depot boxes | amount / time `>= 0` |
| `R_q_sys` | Systemic IV administration rate of substance `q` into blood `c` | amount / time `>= 0` |
| `r_react` | Antigen-driven reactivation rate of memory CAR-T cells back into effectors | `>= 0` (1 / time) |
| `R_vol_inj` | Total physical liquid carrier volume injection rate of needle depot | volume / time `>= 0` |
| `rate2_i` | Decoupled positive Stage 2 instantaneous transition rate in box `i` | `>= 0` |
| `rate3_i` | Decoupled positive Stage 3 instantaneous transition rate in box `i` | `>= 0` |
| `rew(s -> s_next, s_target)` | Number of live `s_target` cells produced by transition `s -> s_next` | `{0, 1, 2}` |
| `rf_CAR` | Passive interstitial fluid-drag carry factor for CAR-T cells | `[0, 1]` |
| `rf_q` | Interstitial tissue convective sieving factor for substance `q` | `[0, 1]` |
| `rf_vasc_q` | Transvascular capillary-wall convective sieving factor for substance `q` | `[0, 1]` |
| `rho_CAR_loc` | Maximum local antigen-driven CAR-T proliferation rate | `>= 0` (1 / time) |
| `rho_prime_0` | Baseline systemic antigen-driven endogenous T-cell priming rate | `>= 0` (1 / time) |
| `rho_prime_eff` | Immunotherapy- and steroid-modulated systemic T-cell priming rate | `>= 0` (1 / time) |
| `rho_T_loc` | Maximum local IL-2-driven endogenous T-cell proliferation rate | `>= 0` (1 / time) |
| `s` | Source discrete live cell state index (`s in Set_live`) | discrete state |
| `s_E` | Baseline systemic bone-marrow/lymphoid production rate of naive T cells | cells / time `>= 0` |
| `s_Mac_i` | Baseline vascular macrophage influx rate per unit grid volume in box `i` | cells / (vol*time) `>= 0` |
| `s_next` | Target discrete outcome state index (`s_next in Set_total`) | discrete state |
| `s_rad(s)` | Intrinsic radiosensitivity multiplier of cell state `s` | `> 0` |
| `Set_cancer` | Set of all discrete live cancer cell states | finite set |
| `Set_clones` | Set of all modeled cancer genetic clone labels | finite set |
| `Set_comp` | Set of all PK compartments (`{p_body, c, c_non} U Set_grid_active(t)`) | finite set |
| `Set_death` | Set of all cell death outcome states `(death, mode)` | finite set |
| `Set_grid_active(t)` | Set of all currently active leaf 3D grid box indices at time `t` | finite set |
| `Set_grid_tumor` | Set of active grid boxes lying inside the initial tumor at `t = 0` | finite set |
| `Set_healthy` | Set of all discrete live resident healthy cell states | finite set |
| `Set_int` | Set of 3D grid boxes targeted by surgery or local ablation | finite set |
| `Set_lineages` | Set of all modeled resident healthy tissue cell lineage labels | finite set |
| `Set_live` | Combined set of all live integer cell states (`Set_cancer U Set_healthy`) | finite set |
| `Set_loc_q` | Set of active grid boxes running local ODEs for locally injected substance `q` | finite set |
| `Set_Nc` | Set of well-perfused active grid boxes | subset of `Set_grid_active(t)` |
| `Set_Np` | Set of poorly perfused active grid boxes | subset of `Set_grid_active(t)` |
| `Set_Sc` | Combined central compartment set (`{c, c_non} U Set_Nc`) | finite set |
| `Set_sen` | Subset of all live senescent cell states (`phase(s) = sen`) | subset of `Set_live` |
| `Set_single` | Combined set of single live states and death states (`Set_live U Set_death`) | finite set |
| `Set_Sp` | Combined peripheral compartment set (`{p_body} U Set_Np`) | finite set |
| `Set_sub` | Set of all modeled chemical substances across all three PK categories | finite set |
| `Set_sub_dyn` | Category 1 dynamic substances (chemo, active systemic metabolites, biologics) | partition of `Set_sub` |
| `Set_sub_endo` | Category 3 endogenous / tumor-produced substances (`MMP`, `acid`, `lysis`, local prodrugs) | partition of `Set_sub` |
| `Set_sub_homeo` | Category 2 homeostatic arterial-clamped substances (`O2`, glucose, nutrients) | partition of `Set_sub` |
| `Set_total` | Full Markov target outcome space (`Set_single U Set_tuple`) | finite set |
| `Set_tuple` | Set of all valid daughter-cell pairs `(s_d1, s_d2)` produced by cell division | finite set |
| `sigma_CRS` | Systemic CRS cytokine release rate per engaged tumor CAR-T unit | conc / (cell*time) `>= 0` |
| `sigma_CRS_IL2` | Systemic CRS cytokine release rate from high-dose IL-2 T-cell activation | conc / (cell*time) `>= 0` |
| `sigma_CRS_off` | Systemic CRS cytokine release rate from off-tumor circulating CAR-T engagement | conc / (cell*time) `>= 0` |
| `sigma_lysis(mode)` | Lysis/DAMP signal release intensity per unit lysed cell volume for `mode` | amount / volume `>= 0` |
| `sigma_sasp_s` | Continuous SASP signal secretion rate per senescent cell `s in Set_sen` | amount / (cell*time) `>= 0` |
| `Stem_u(t)` | Proliferating stem-cell pool in Friberg fast-renewing tissue `u` | count or conc `>= 0` |
| `Suit_ij,s(t)` | Dimensionless neighbor crawling suitability/resistance factor from `i` to `j` | `>= 0` |
| `Surv_i(s, t1, t)` | Survival probability that no Stage 1 event happens to state `s` in `[t1, t]` | `(0, 1]` |
| `t` | Current simulation time | time `>= 0` |
| `T` | Total simulation time horizon | time `> 0` |
| `t_int` | Scheduled discrete surgical resection or local ablation time | time `>= 0` |
| `T_nbr_flux_iA(t)` | Net conservative neighbor flux of active endogenous T cells into box `i` | cells / time |
| `T_nbr_flux_iX(t)` | Net conservative neighbor flux of exhausted endogenous T cells into box `i` | cells / time |
| `t_rad` | Scheduled discrete fractionated radiotherapy delivery time | time `>= 0` |
| `targetCellSize_i,s(t)` | Substance-dependent target individual cell volume of state `s` in box `i` | volume `> 0` |
| `tau_mig_i,s(t)` | Integrated out-migration hazard of state `s` over `[t, t + dt]` | `>= 0` |
| `tau_vol_s` | Exponential relaxation lag time constant for osmotic cell volume adjustment | time `> 0` |
| `tol_loc_q` | Concentration tolerance for a well-perfused box to exit `Set_loc_q` | concentration `> 0` |
| `Tr_u,idx(t)` | Maturation transit compartment `idx` (`1..m_tr_u`) in Friberg tissue `u` | count or conc `>= 0` |
| `Trans_i(s, s_next)` | Full one-step Markov transition probability from `s` to `s_next` in box `i` | `[0, 1]` |
| `TrueDeath_ablate_i,s` | Integer count of state `s` cells killed instantaneously by local ablation at `t_int` | integer `>= 0` |
| `TrueDeath_i,s(t2, mode)` | Integer count of state `s` cells that truly died via `mode` in Markov step (excludes dividing parents) | integer `>= 0` |
| `TrueDeath_rad_i,s` | Integer count of state `s` cells killed instantaneously by prompt radiation hit at `t_rad` | integer `>= 0` |
| `u` | Fast-renewing Friberg tissue label (or dummy integration/field variable in context) | tissue label |
| `u_floor` | Hard physical lower density floor for monotone octree split reconstruction | `>= 0` |
| `V_cell_b` | Usable cellular volume of biopsy sample `b` | volume `>= 0` |
| `V_cell_biop` | Combined usable cellular volume across all biopsy samples | volume `> 0` |
| `V_cell_i0` | Initial cellular volume of grid box `i` from imaging at `t = 0` | volume `>= 0` |
| `V_cell_tumor` | Total cellular volume of the tumor mass from imaging at `t = 0` | volume `> 0` |
| `V_drain_max_i` | Maximum free fluid volume safely drainable from box `i` above `VolFluid_min_i` | volume `>= 0` |
| `V_geom_i` | Fixed geometric volume of grid box `i` | volume `> 0` |
| `V_max_box` | Maximum permitted merged octree box volume | volume `> 0` |
| `V_min_box` | Minimum permitted split octree box volume | volume `> 0` |
| `V_phys_i(t)` | Actual physical tissue volume of all contents inside box `i` at time `t` | volume `>= 0` |
| `VolCell_i` | Physical volume of all live cells (integer Markov plus continuous immune pools) in box `i` | volume `>= 0` |
| `VolDead_b` | Volume of dead necrotic debris measured in biopsy sample `b` | volume `>= 0` |
| `VolDead_i` | Physical volume of uncleared dead cell debris inside box `i` | volume `>= 0` |
| `VolDead_inflow_i` | New solid dead-debris volume added to `VolDead_i` in one step | volume `>= 0` |
| `VolECM_b` | Volume of extracellular matrix scaffolding measured in biopsy sample `b` | volume `>= 0` |
| `VolECM_i` | Physical hydrated volume of extracellular matrix inside box `i` | volume `>= 0` |
| `VolFluid_i` | Physical volume of free interstitial fluid inside box `i` | volume `>= 0` |
| `VolFluid_min_i` | Minimum non-drainable free interstitial fluid floor in box `i` | volume `>= 0` |
| `VolOther_i` | Physical volume of other explicitly modeled acellular space (e.g., vessel lumens) in box `i` | volume `>= 0` |
| `w_CAR_i` | Spatial depot weight for direct intratumoral CAR-T injection into box `i` | `[0, 1]`, sums to 1 |
| `w_comp` | Weight of cell-state composition distance `d_comp_ij` in `Dissim_ij` | `[0, 1]`, sums to 1 |
| `w_conc` | Weight of microenvironment Hill distance `d_conc_ij` in `Dissim_ij` | `[0, 1]`, sums to 1 |
| `w_dens` | Weight of physical volume-fraction distance `d_dens_ij` in `Dissim_ij` | `[0, 1]`, sums to 1 |
| `w_imm(mode)` | Immunogenicity weight of death pathway `mode` for systemic T-cell priming | `>= 0` |
| `w_inj_q,i` | Spatial depot weight for direct intratumoral injection of substance `q` into box `i` | `[0, 1]`, sums to 1 |
| `W_marrow(t)` | Bone-marrow health proxy count (`W_lymphocytes` or `W_neutrophils`) fed into immune supply | `>= 0` |
| `W_marrow0` | Healthy baseline bone-marrow proxy count | `> 0` |
| `w_split_m(u)` | Conservative child split weight (`m = 1..8`) reconstructed for field `u` | `[0, 1]`, sums to 1 |
| `W_u(t)` | Mature functional cell count or concentration in Friberg tissue `u` | `>= 0` |
| `W_u0` | Healthy baseline mature functional level in Friberg tissue `u` | `> 0` |
| `W_u_crit` | Clinical minimum safety floor on mature level `W_u(t)` in Friberg tissue `u` | `> 0` |
| `weight2_i` | Normalized instantaneous Stage 2 outcome weight in box `i` | `[0, 1]` |
| `weight3_i` | Normalized instantaneous Stage 3 outcome weight in box `i` | `[0, 1]` |
| `x` | 3D spatial position vector `(x1, x2, x3)` | 3D point in `R^3` |
| `x_box_i` | 3D center coordinate of grid box `i` | 3D point in `D_domain` |
| `x_center` | Reference center of the tumor (lowest perfusion point) | 3D point in `D_tumor(0)` |
| `x_coord_b` | 3D spatial coordinate of biopsy sample `b` | 3D point in `D_tumor(0)` |

---

## Short Glossary of Biology Words

- **Ablation:** Destroying tumor tissue in place using extreme cold (cryoablation), heat (radiofrequency or microwave ablation), or focused ultrasound (HIFU), without cutting it out of the body.
- **Acidosis:** Acid buildup (low pH) in tissue, caused when poorly oxygenated tumor cells switch to fast sugar fermentation (glycolysis) and pump out lactic acid.
- **Angiogenesis:** The growth of new blood vessels into a tumor.
- **Antigen:** A protein marker on or inside a cell that immune cells can recognize as a target.
- **Antigen escape:** When cancer cells mutate and stop showing the target antigen (such as `alpha_CAR = 0`), allowing them to survive immune or CAR-T attack.
- **Apoptosis:** Neat, programmed cell suicide where a cell shrinks and packages its remains cleanly, causing little inflammation.
- **Biopsy:** A small physical sample of tissue removed with a needle for laboratory testing.
- **CAR-T cell:** A patient's own T cell genetically engineered in a lab to recognize a chosen cancer surface marker and kill matching tumor cells.
- **Cell cycle:** The ordered steps a cell follows to grow and divide (`G0` resting, `G1` growth, `S` DNA copying, `G2M` preparation and splitting).
- **Checkpoint inhibitor:** An immunotherapy drug (like anti-PD-1 or anti-CTLA-4) that blocks tumor "stop" signals so T cells stay active.
- **Clone:** A group of cancer cells that share the same set of genetic mutations.
- **Cytokine:** A signaling protein released by cells to coordinate immune responses and inflammation (for example, IL-2 or IL-6).
- **Cytokine Release Syndrome (CRS):** A dangerous body-wide inflammatory storm caused when many activated CAR-T cells and macrophages flood the blood with cytokines.
- **DAMPs:** Damage-Associated Molecular Patterns: alarm molecules spilled out when a cell ruptures (necrosis), alerting and recruiting immune cells.
- **Dedifferentiation:** When a more mature cancer cell slides backward into an immature, stem-like state under stress.
- **Epitope spreading:** When killing tumor cells (for example with CAR-T or radiation) spills secondary tumor antigens that wake up natural T cells to attack other clones, even clones lacking the original CAR target.
- **Exhaustion (T cell):** A tired, dysfunctional state where T cells stop killing effectively after prolonged exposure to tumor checkpoints, low oxygen, or acid.
- **Extracellular matrix (ECM):** The wet structural protein web (such as collagen) surrounding cells inside solid tissue.
- **Fractionation (radiotherapy):** Splitting a total radiation dose into many small daily treatments so healthy tissue can repair DNA damage between sessions.
- **Hypoxia:** Low oxygen levels in tissue, common in poorly perfused tumor interiors.
- **ICANS:** Immune Effector Cell-Associated Neurotoxicity Syndrome: brain and nervous system side effects triggered by severe CRS and CAR-T cells crossing a disrupted blood-brain barrier.
- **Immunoediting:** Natural selection of tumor clones by the immune system, where visible clones get killed and hidden clones survive and take over.
- **Interstitial fluid:** Free water filling the tiny gaps between cells and ECM fibers.
- **irAE:** Immune-Related Adverse Event: autoimmune inflammation of healthy organs (such as colon, lungs, liver, or heart) caused by checkpoint inhibitor drugs.
- **Lymphatic vessels:** Tiny drainage channels that carry excess interstitial fluid out of healthy tissue; often crushed or missing inside solid tumor cores.
- **Lymphodepletion:** Giving chemotherapy before CAR-T infusion to clear out existing immune cells, freeing up homeostatic growth signals so infused CAR-T cells expand strongly.
- **Macrophage:** An innate cleanup immune cell that eats dead cell debris (phagocytosis) and presents tumor antigens to prime T cells.
- **Metabolite:** A chemical byproduct formed when the body or tumor cells break down a drug (or when cells process nutrients).
- **Mitosis / Mitotic catastrophe:** Mitosis is cell division into two daughters. Mitotic catastrophe is failed division caused by heavy DNA damage, leading to cell death.
- **MMP (Matrix Metalloproteinase):** Enzymes secreted by invasive tumor cells, fibroblasts, and macrophages that chew through the ECM scaffold.
- **Mutation:** A permanent change in a cell's DNA sequence.
- **Myelosuppression:** Temporary drop in bone-marrow blood cell production (especially white blood cells / neutrophils) after chemotherapy.
- **Necrosis / Necrotic core:** Messy cell death where a cell swells and bursts open, spilling toxic contents; a dead interior region of a tumor is a necrotic core.
- **OER (Oxygen Enhancement Ratio):** The factor (typically 2.5 to 3) by which well-oxygenated cells are more sensitive to radiation than oxygen-starved cells.
- **Perfusion:** Blood flow delivering oxygen, nutrients, and drugs through tissue.
- **Pharmacodynamics (PD):** What a drug does to cells and organs as a function of concentration.
- **Pharmacokinetics (PK):** What the body does to a drug (absorption, distribution, metabolism, and elimination).
- **Plasticity:** Reversible switching of a cell's behavior or maturity state without a permanent DNA mutation.
- **Prodrug:** An inactive or weak drug that must be chemically converted (in the liver or inside hypoxic tumor cells) into its active cancer-killing form.
- **Quiescence (`G0`):** A reversible resting state outside the active cell-division cycle.
- **SASP:** Senescence-Associated Secretory Phenotype: inflammatory signals continuously secreted by senescent cells.
- **Senescence:** Permanent exit from the cell cycle (`phase = sen`) where a damaged cell stops dividing forever without immediately dying.
- **Stem-like cell:** An immature cell (`mat = 0`) capable of self-renewal and often more resistant to chemotherapy and radiation.
- **Stroma:** Supporting non-cancer tissue around tumor cells (fibroblasts, blood vessels, ECM).
- **T cell:** An adaptive immune hunter cell that recognizes specific tumor antigens and kills matching cancer cells.
- **Tocilizumab:** An anti-IL-6-receptor antibody rescue drug used to calm severe CRS without stopping CAR-T tumor killing.
- **Warburg / Pasteur effect:** Tumor cells' tendency to produce lactic acid even with oxygen present (Warburg), and to ramp up acid production even further when oxygen is low (Pasteur).

---