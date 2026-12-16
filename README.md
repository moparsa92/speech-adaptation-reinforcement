# Speech Error Adaptation Modulated by Reinforcement Feedback: A Behavioral Study

MATLAB code for the behavioral analysis of a real-time auditory perturbation study. Participants produced the words HEP, HEAD and HECK while hearing their own voice through headphones. On selected trials, the vowel they heard was shifted in real time (Audapter) toward /æ/: F1 was raised and F2 lowered. Each perturbed trial was followed by reinforcement feedback, a green (positive) or red (negative) circle. The code measures how participants corrected their speech within a perturbed trial and adapted it on the following trials, and how this depended on the feedback.

## Task design

- Trials come in sequences of 5 (short) or 7 (long) trials. Trials T2 and T3 are perturbed and followed by feedback. All other trials are unperturbed.
- There are four sequence types, defined by the feedback on T2 and T3: `++` (green, green), `--` (red, red), `-+` (red, green) and `+-` (green, red). Feedback is pre-assigned.

## Analysis (`RLVAR_Behavioral.m`)

**1. Trial table.** For each participant and block, the script reads the trial design (`expDesign.mat`: position, sequence type, feedback, perturbation size and angle) and the checked vowel data (`extVowelData.mat`: vowel onset and offset, bad trials, F1/F2 tracks). It builds one table with one row per trial.

**2. Formant change from baseline** (as in Sreedhar & Daliri, 2025)
- **Baseline:** for each participant and word, the mean F1/F2 track of the unperturbed trials T1, T5, T6 and T7, each time-normalised to 100 points. T4 is left out because it follows a perturbed trial.
- **Change:** ΔF(t) = F(t) − baseline(t) over the first 400 ms of the vowel. Bad trials and vowels shorter than 400 ms are excluded.
- **Windows:** early = mean ΔF over 0–100 ms, before auditory feedback can change the response. Late = mean ΔF over 300–400 ms.
- **Direction:** because the perturbation raises F1 and lowers F2, ΔF1 < 0 and ΔF2 > 0 oppose it.

**3. Responses**
- **Corrective (within trial):** late − early on the perturbed trial (T2, T3).
- **Adaptive (next trial):** early(T3) − early(T1) after T2, and early(T4) − early(T1) after T3.
- **Trial-to-trial change after feedback:** early(T3) − early(T2) after the T2 feedback, and early(T4) − early(T3) after the T3 feedback.
- **Compensation on the /ɛ/–/æ/ line:** the F1/F2 change is projected onto each participant's /ɛ/→/æ/ direction and expressed in % of the /ɛ/–/æ/ distance. Positive values oppose the perturbation.

**4. Statistics**
- Participant means are compared against zero with t-tests, using Benjamini–Hochberg FDR correction.
- Effects of feedback are tested with linear mixed-effects models on single sequences or feedback events, with a random intercept per participant (`fitlme`; F-tests with Satterthwaite degrees of freedom for the factorial models). For example: `Response ~ FeedbackT2 * FeedbackT3 + (1|Subject)`, `Response ~ Feedback + (1|Subject)` and `Response ~ Feedback * Step + (1|Subject)`.

**5. Figures**

| Figure | Content |
|---|---|
| 1 | Distance from baseline at each trial position (early and late window; short and long sequences) |
| 2 | ΔF1 and ΔF2 time courses over the vowel at T1–T5 |
| 3 | Corrective and adaptive responses for each sequence type (% of perturbation) |
| 4 | First 100 ms of T1–T5 on one time axis |
| 5 | Early-window change across the sequence |
| 6 | Early-window change relative to T1 |
| 7 | Early-window change relative to T2 |
| 8 | Effect of feedback on adaptation (change from T2) |
| 9 | Trial-to-trial change after green vs. red feedback |
| 10 | Change after green vs. red feedback, both feedback events pooled |
| 11 | Compensation on the /ɛ/–/æ/ line after green vs. red feedback |

Group values are mean ± SEM across participants, computed after averaging within each participant. Every figure is saved as PNG (300 dpi) and PDF, and every statistics table as CSV, in `Figures/`.

## How to run

Requirements: MATLAB R2023a or later with the Statistics and Machine Learning Toolbox.

```
<analysis folder>/
    RLVAR_Behavioral.m
    Data/<participant>/RLVAR_MainTask_Study4A5/Block<N>/<participant>_expDesign.mat
                                                       extVowelData.mat
```
In MATLAB, from the analysis folder:
```matlab
RLVAR_Behavioral
```
Every sub-folder of `Data` is one participant. Participants to leave out go in `excludeSubs`. Set `reloadData = false` to reuse the saved trial table.

## Data availability

The data come from human participants and are not included. The dataset was collected at Arizona State University under an approved IRB protocol. It is available upon reasonable request from the last author, Dr. Ayoub Daliri (ayoub.daliri@asu.edu).

## License

MIT, see [LICENSE](LICENSE).
