# Tutorial on final size calculation

A short, hands-on tutorial on how to calculate the **final size** of an epidemic, meaning the total number (or proportion) of people infected once the outbreak is over, in deterministic SIR-type models.

Each notebook works through the math first and then implements it in Python. Every analytical result is checked against a direct numerical integration of the model equations.

This tutorial was developed for the publication 'A data-driven framework combining machine learning and mechanistic modeling for measles risk assessment at the municipal level' (preprint link to be made available soon)

| Notebook | Model | Methods | Open |
|---|---|---|---|
| [`fsize_notebook1.ipynb`](fsize_notebook1.ipynb) | Classic SIR, homogeneous mixing | Closed-form solution with the Lambert *W* function vs. ODE integration | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/denisecammarota/fsize-calculation/blob/main/fsize_notebook1.ipynb) |
| [`fsize_notebook2.ipynb`](fsize_notebook2.ipynb) | Age-structured SIR, mixing given by a contact matrix | ODE integration vs. solving the coupled final-size equations with `scipy.optimize.root` | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/denisecammarota/fsize-calculation/blob/main/fsize_notebook2.ipynb) |

## What you will learn

### Notebook I: homogeneous SIR

Starting from the SIR equations

$$
\frac{dS}{dt} = -\beta S I, \qquad
\frac{dI}{dt} = \beta S I - \gamma I, \qquad
\frac{dR}{dt} = \gamma I,
$$

with $\mathcal{R}_0 = \beta/\gamma$, the notebook derives the implicit final-size relation

$$
S(\infty) = S_0 \, e^{-\mathcal{R}_0 \left(R(\infty) - R(0)\right)}, \qquad S(\infty) + R(\infty) = 1,
$$

and solves it in closed form with the Lambert *W* function. The final size is $C_\infty = R(\infty) - R(0)$.

It covers:
- an **emerging** infection ($R(0) = 0$) and a **re-emerging** one ($R(0) = 0.5$), for $\mathcal{R}_0 = 1, \dots, 14$;
- a comparison of the analytical result with a long (10-year) numerical integration of the ODEs.

### Notebook II: age-structured SIR

The population is split into 16 five-year age groups (0–80). Transmission is $\beta_{ij} = \beta_0 C_{ij}$, where $C_{ij}$ is a contact matrix:

$$
\frac{dS_i}{dt} = -\sum_j \beta_{ij} I_j \frac{S_i}{N_i}, \qquad
\frac{dI_i}{dt} = \sum_j \beta_{ij} I_j \frac{S_i}{N_i} - \gamma I_i, \qquad
\frac{dR_i}{dt} = \gamma I_i .
$$

$\beta_0$ is chosen so that $\mathcal{R}_0 = \beta_0\,\rho(C)/\gamma$ takes the value you want, where $\rho(C)$ is the largest eigenvalue (spectral radius) of $C$.

The notebook computes the final size per age group in two ways:
1. **ODE integration**: run the model long enough for the epidemic to end.
2. **Final-size equations**: solve the coupled system

$$
\log S_i(\infty) - \log S_i(0) = \frac{1}{N_i} \sum_j R_{ij} \left(S_j(\infty) - S_j(0)\right), \qquad R_{ij} = \beta_{ij}/\gamma,
$$

   numerically with `scipy.optimize.root`. Age groups with no susceptibles are left out of the solve.

The worked example is measles-like ($\mathcal{R}_0 = 15$, 7-day recovery period) in the population of São Paulo, using illustrative susceptibility levels per age group.

## Data

- [`contact_matrix.csv`](contact_matrix.csv): a 16 × 16 contact matrix for **urban Brazil** from Prem *et al.* The first column and the header hold the age-group labels (`00_05`, `05_10`, …, `75_80`). Entry $C_{ij}$ is the mean daily number of contacts an individual in age group $i$ has with individuals in age group $j$.

> Prem K, *et al.* "Projecting contact matrices in 177 geographical regions: An update and comparison with empirical data for the COVID-19 era." *PLOS Computational Biology* 17(7): e1009098 (2021). https://doi.org/10.1371/journal.pcbi.1009098

## Running the notebooks

The easiest way is the **Open in Colab** badges above. Nothing needs to be installed.

To run them locally, use Python 3 with:

```bash
pip install numpy scipy pandas matplotlib jupyter
```

```bash
jupyter notebook
```

Notebook II reads `contact_matrix.csv` from the working directory. In Colab, upload the file to the session first, or load it straight from GitHub:

```python
cm = pd.read_csv("https://raw.githubusercontent.com/denisecammarota/fsize-calculation/main/contact_matrix.csv")
```

## Assumptions and caveats

- The models are deterministic and closed: no births, deaths or migration.
- The recovery rate $\gamma$ is the same for every age group.
- The initial number of infected is assumed to be negligible in the final-size derivations.
- In Notebook II, the optimizer can be numerically unstable at low $\mathcal{R}_0$ and sometimes gives small negative final sizes. Changing the method, the initial guess or the tolerances can improve agreement with the ODE results.
