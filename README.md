# When Does a Bit Error Become a Missed Heartbeat?

**Diagnosis-aware coding and modulation for wearable ECG telemetry. We send 22 annotated patients from the MIT-BIH Arrhythmia Database through ten simulated wireless links, on a plain noise channel and on a body-worn fading channel, and score what arrives the way a heart monitor would: missed and false beats, false pause alarms, and wrong heart rates.**

By **Harshita Adlakha** (Bangalore Institute of Technology; Blue Marble Space Institute of Science) and **Paras Adlakha** (Cornell University). Manuscript prepared for the *IEEE Journal of Biomedical and Health Informatics*.

**▶ [Project page](https://parasadlakha.github.io/missed-heartbeat/)** · **📄 [Paper (PDF)](docs/report/MissedHeartbeat-paper.pdf)** · [Supplementary Material](docs/report/MissedHeartbeat-supplement.pdf) · [Extended data: all code and every operating point](docs/report/MissedHeartbeat-extended-data.pdf) · **🎬 [Pitch video, 4 min](docs/video/MissedHeartbeat-pitch.mp4)** · [Demo, 1:24](docs/video/MissedHeartbeat-demo.mp4) · **📑 [Slides (PDF)](docs/slides/MissedHeartbeat-slides.pdf)** · [PowerPoint](docs/slides/MissedHeartbeat-slides.pptx)

![The simulated telemetry chain](docs/img/fig1_system.png)

*Every one-second packet of every test patient goes through source coding, channel coding, modulation, the channel, decoding and a QRS detector; the detector's output is scored against the cardiologists' labels under ANSI/AAMI EC57.*

**Contents:** [The problem](#the-problem) · [What we did](#what-we-did) · [Results](#results) · [Body-worn fading](#body-worn-fading) · [Show or blank?](#show-or-blank-a-corrupted-packet) · [Validation](#validation) · [Real numbers](#real-numbers) · [Run it yourself](#run-it-yourself) · [Reproducing everything](#reproducing-everything) · [Repository layout](#repository-layout) · [What we learned](#what-we-learned) · [Limitations](#limitations-and-next-steps) · [Authors](#authors) · [References](#references) · [Licence](#licence)

---

## The problem

An ECG patch that streams to a phone can follow a patient home. Its radio is the weakest part: the patch runs on a coin cell, the antenna sits against the body, and the phone ends up in a pocket or on a charger in the next room. Bits will be lost.

Engineers describe such a link by its bit error rate (BER). A clinician never sees bits. What reaches the ward is a trace, a heart rate and alarms, produced by a beat detector running on whatever was decoded.

- A flipped least-significant bit moves one sample by 5 µV. A flipped most-significant bit draws a **5 mV spike** that a detector counts as a beat.
- With a variable-length (Huffman) code, one error can shift every later codeword in the packet.
- Monitor alarms are already a safety problem: in one ICU study, **88.8% of arrhythmia alarms** reviewed by experts were false (Drew et al., 2014).

**Question:** which combinations of standard source codes, channel codes and modulation keep a wearable ECG clinically usable, and how much received power does each need?

## What we did

| | |
|---|---|
| **Patients** | MIT-BIH Arrhythmia Database, MLII lead, 360 Hz. Inter-patient split of de Chazal et al.: the Huffman code is trained on DS1 (22 patients); every result is on DS2 (22 other patients), 39,710 one-second packets per operating point, 9.2 scored hours |
| **Source codes** | 11-bit PCM (3960 bit/s) or DPCM + length-limited Huffman (1582 bit/s on average, lossless) |
| **Channel codes** | none, Hamming (7,4), BCH (15,7), K=7 rate-1/2 convolutional (133,171) with hard- or soft-decision Viterbi |
| **Modulation and channel** | BPSK in a signal-space vector channel on AWGN; Rayleigh fading with Clarke's spectrum (walking 8.2 Hz, rest 0.82 Hz) and a 32-column interleaver per packet. Six modulations and DSSS are validated too |
| **Clinician proxy** | Pan–Tompkins QRS detector written from scratch, run on each whole received record |
| **Scoring** | ANSI/AAMI EC57: ±150 ms matching, first 5 min excluded. Excess missed and false beats per patient-hour, false pause alarms (3 s), heart-rate error (>10 beats/min in 10-s windows), PRD, BER |
| **Display policies** | *show* corrupted packets, or *blank* them (flat line at the last good value) |
| **Ranking** | the received C/N0 (dB-Hz) at which each design first meets a clinical target: ≤10 extra missed and ≤10 extra false beats per hour, heart rate wrong in ≤1% of windows |

## Results

**Same BER, very different harm.** At BER 2.4×10⁻³ (both uncoded links at 6 dB):

| Link | Missed beats/h | False beats/h | HR wrong | PRD |
|---|---|---|---|---|
| 11-bit PCM | 46 | 645 | 36% | 79% |
| DPCM + Huffman | 55 | 112 | 5.6% | 116% |

PRD ranks the links the wrong way round. And spikes inside real pauses are counted as beats: the uncoded PCM link **hid 97% of the 33 true pauses**.

**Ranked by received power** (Table I of the paper):

| Design | AWGN, show | AWGN, blank | Fading (walking), show | Fading, blank |
|---|---|---|---|---|
| PCM, uncoded | 46 dB-Hz | 47 | 76 | not met |
| PCM + Hamming (7,4) | 46 | 47 | 60 | 70 |
| PCM + BCH (15,7) | 45 | 46 | 56 | 62 |
| PCM + conv., hard | 42 | 44 | 50 | 54 |
| PCM + conv., soft | 40 | 42 | 44 | 46 |
| Huffman, uncoded | 41 | 43 | 64 | not met |
| Huffman + Hamming (7,4) | 40 | 43 | 52 | 64 |
| Huffman + BCH (15,7) | 40 | 42 | 48 | 56 |
| Huffman + conv., hard | 38 | 39 | 44 | 50 |
| **Huffman + conv., soft** | **35** | **37** | **38** | **41** |

On AWGN the best design needs **11 dB less** (95% patient-bootstrap interval 10–11 dB) than uncoded PCM (a 12.6-fold cut in radiated power): 4 dB from compression and 7 dB from coding. Observed coding gains follow the asymptotic textbook values (block codes 0–1 dB, convolutional 6 dB soft, 3–4 dB hard). Clinically equivalent designs differ by two orders of magnitude in BER and from 1.5% to 21.7% in PRD, so **no single BER or PRD target describes a clinically adequate link**.

![Excess missed and false beats against received power](docs/img/fig6_cost_vs_cn0.png)

## Body-worn fading

| Case (Huffman + conv., soft) | C/N0 needed |
|---|---|
| AWGN | 35 dB-Hz |
| Walking, interleaved | 38 dB-Hz |
| Walking, no interleaver | 56 dB-Hz |
| At rest, interleaved | 47 dB-Hz |

- Fading widens the best-to-worst gap from 11 dB to **38 dB** [36, 40] (about 6000× in power). The best design loses only 3 dB; uncoded links lose 23–30 dB.
- Block codes, nearly useless on AWGN, gain **12–20 dB** once an interleaver turns each fade into scattered errors.
- Interleaving is worth **18 dB**. A patient **at rest needs 9 dB more** than a walking one: a slow fade spans a whole packet.

![Fading: BER check and clinical cost](docs/img/fig9_fading.png)

## Show or blank a corrupted packet?

- **Show:** false beats, wrong heart rates, and real pauses hidden by spikes.
- **Blank:** nearly no false beats, but **hundreds of false pause alarms per hour** near the edge of coverage (316/h for uncoded PCM at 8 dB; 384/h for the soft-decision Huffman link at 2 dB, against 0.5 and 0.3 when shown).
- A third option follows: report **signal loss** and suspend rhythm alarms for those seconds. That trade-off belongs to the clinicians.

![False pause alarms and heart-rate error](docs/img/fig7_alarms_hr.png)

## Validation

Every block is checked against theory before any patient is simulated.

| Check | Result |
|---|---|
| Six modulations (BPSK, QPSK, 16-QAM, coherent and noncoherent BFSK, DBPSK) | within 2.5% of closed form wherever BER > 10⁻³ |
| BPSK on a sampled carrier, Hilbert-transform receiver | within 4% at 16 cycles per bit (12% off at 4 cycles per bit: the narrowband limit) |
| Hamming and BCH | 2.3×10⁻³ vs 2.33×10⁻³, and 1.9×10⁻³ vs 2.4×10⁻³ at 6 dB |
| Convolutional, soft | union bound tight below 10⁻³ (5.4×10⁻⁴ vs 5.1×10⁻⁴ at 3 dB) |
| Rayleigh fading, uncoded | within 7% of ½(1−√(γ/(1+γ))) up to 25 dB; autocorrelation within 0.067 of 1+J₀² |
| Detector on clean DS2 records | Se 99.71%, +P 99.86% |

![Validation on AWGN](docs/img/fig2_mod_validation.png)

## Real numbers

| | |
|---|---|
| Patients / scored hours | 22 / 9.2 (11 patient-hours) |
| Packets per operating point | 39,710 |
| Link designs | 10 on AWGN, 10 on fading plus 3 extra fading cases |
| Simulation jobs | 48 (19 AWGN, 29 fading), each checkpointed after every patient |
| Huffman table | 227 codewords + escape, max 16 bits; 4.38 bits per difference, 0.11 bit above the test entropy |
| Compute | AWGN grid: a few hours on a laptop; fading grid: about a day |

## Run it yourself

Requirements: GNU Octave (results were produced with 11.3) or MATLAB; no toolboxes.

```sh
git clone https://github.com/ParasAdlakha/missed-heartbeat
cd missed-heartbeat
sh fetch_mitdb.sh          # downloads MIT-BIH v1.0.0 from PhysioNet into data/mitdb/
```

Then in Octave, from `code/`:

```matlab
build_cache         % data/mitdb_cache.mat (MLII + annotations, once)
ecg_demo            % 2-minute live walkthrough on one patient
make_figures        % redraw every figure from results/
target_table        % Table I (AWGN); see below for the fading column
```

## Reproducing everything

| Step | Command (from `code/`) | Output |
|---|---|---|
| 1 | `build_cache` | `data/mitdb_cache.mat` |
| 2 | `exp1_validation` | modulation and code BER against theory |
| 3 | `exp5_entropy` | source entropy and Huffman rate |
| 4 | `sh run_jobs.sh jobs_all.txt 7` | 19 AWGN jobs, `results/ecg_*.mat` |
| 5 | `exp6_fading_validation` | fading channel against theory |
| 6 | `sh run_jobs.sh jobs_fading.txt 6` | 29 fading jobs |
| 7 | `merge_results` | joins chunked runs |
| 8 | `exp4_dsss` | spread spectrum against a jammer (supplement) |
| 9 | `fig_strips`, `make_figures`, `target_table`, `appendix_tables` | figures and tables |
| 10 | `bootstrap_ci` | patient-bootstrap 95% intervals of every threshold (about a minute) |

Fading column of Table I:

```matlab
c = {'pcm_none','pcm_ham','pcm_bch','pcm_convH','pcm_convS','huff_none','huff_ham','huff_bch','huff_convH','huff_convS'};
target_table([], strcat('fad_', c), 'target_table_fading.txt')
```

`run_jobs.sh` runs each line of a jobs file as its own Octave process (set `OCTAVE=/path/to/octave-cli` if needed). `run_ecg` checkpoints after every patient and resumes where it stopped. Seeds are fixed per design, patient and operating point, so the ECG results reproduce exactly.

## Repository layout

| Path | Contents |
|---|---|
| `code/` | simulator, experiments, figure and table scripts, `ecg_demo` |
| `code/fading_bpsk.m` | Rayleigh fading (Zheng–Xiao sum of sinusoids, Clarke spectrum) with per-packet interleaver |
| `code/viterbi_k7.m` | 64-state Viterbi decoder vectorized across packets |
| `code/pan_tompkins.m`, `code/clinical_metrics.m` | detector and EC57 scoring |
| `results/` | raw results for all 23 links (`ecg_*.mat`), validation results, target tables |
| `docs/` | project page (`index.html`), slides, videos, figures, paper, supplement and extended data |
| `fetch_mitdb.sh` | downloads the MIT-BIH Arrhythmia Database from PhysioNet |

| Stage | Files |
|---|---|
| Data | `read_mitdb`, `build_cache`, `splits` |
| Source coding | `src_encode`, `src_decode`, `train_huffman`, `huff_build` |
| Channel coding | `chan_encode`, `chan_decode`, `block_code`, `conv_poly`, `viterbi_k7` |
| Modulation and channel | `modem_awgn`, `fading_bpsk`, `dsss_bpsk` |
| Clinical scoring | `pan_tompkins`, `clinical_metrics`, `agg` |
| Experiments | `exp1_validation`, `exp4_dsss`, `exp5_entropy`, `exp6_fading_validation`, `run_ecg` |
| Output | `make_figures`, `fig_strips`, `target_table`, `appendix_tables`, `bootstrap_ci`, `merge_results` |

## What we learned

- **Judge a cardiac link in clinical units.** BER and PRD both gave misleading rankings.
- **Compress, interleave, then code with soft decisions.** The patch needs a six-stage shift register; the Viterbi decoder runs on the phone.
- **Fading changes which codes matter.** Interleaved block codes go from useless to worth 12–20 dB.
- **A resting patient is the hard case** for an interleaver confined to one packet.
- **The display policy is a design variable** that moves errors between the patient's risk and the clinician's workload.

## Limitations and next steps

Flat Rayleigh fading with an ideal channel estimate and no body shadowing; BPSK rather than the GFSK of commercial patches; an ideal error check and no retransmission; one detector on one lead; clinical thresholds chosen by us; 9.2 scored hours (one event ≈ 0.1 per patient-hour). Next: measured body-area channels, interleaving across packets, GFSK, PTB-XL, and a blind cardiologist reading of the strips.

## Authors

| | |
|---|---|
| **Harshita Adlakha** | Bangalore Institute of Technology, Bengaluru; Visiting Scholar, Blue Marble Space Institute of Science · ORCID [0009-0008-4987-8363](https://orcid.org/0009-0008-4987-8363) |
| **Paras Adlakha** | Cornell University (corresponding author) · ORCID [0000-0002-8083-5352](https://orcid.org/0000-0002-8083-5352) |

## References

Full list in the paper. Key: Moody & Mark (2001), MIT-BIH · Goldberger et al. (2000), PhysioNet · de Chazal et al. (2004), inter-patient split · ANSI/AAMI EC57 · Pan & Tompkins (1985) · Drew et al. (2014), alarm fatigue · Alesanco & García (2010) · Kang et al. (2011, 2013) · Garudadri et al. (2011) · Naeem (2026) · Clarke (1968) · Zheng & Xiao (2002) · Proakis & Salehi (2008) · Haykin (2014).

## LLM usage

An AI assistant was used in places to help with code analysis and with formatting. All results are produced by the code in this repository.

## Licence

Code: MIT (see `LICENSE`). Data: the MIT-BIH Arrhythmia Database is distributed by PhysioNet under the Open Data Commons Attribution License v1.0 and is not included here; cite Moody & Mark (2001) and Goldberger et al. (2000).
