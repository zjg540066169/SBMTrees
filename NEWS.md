# NEWS for SBMTrees

## Version 1.6 (2026-12-04) - Feature and Bug Fix Release

**Changes:**
- **Model Fixed**: Fixed bugs in CDP.
- **Sequential Imputation**: Supports time-invariant covariates through `time_invariant`.
- **Parallel Computing**: Supports parallel computing through `ncores`.
---

## Version 1.5 (2026-02-06) - Bug Fix Release

**Changes:**
- **Model Fixed**: Fixed `set_data` and `set_Y` functions in BART model.
---

## Version 1.4 (2026-02-03) - Bug Fix Release

**Changes:**
- **Model Fixed**: Modified some functions for prediction and inference.
---

## Version 1.2 (2024-12-10) - Bug Fix Release

**Changes:**
- **Clang-asan Fixes**: Fixed bugs identified by Clang AddressSanitizer (ASan) checks, improving memory safety and stability.

No new features have been added in this release. This release resolves memory-related issues found during ASan testing.

---

## Version 1.1 (2024-12-04) - Initial Release

This release introduces the **SBMTrees** package, which implements a **Bayesian non-parametric framework** for imputing missing covariates and outcomes in longitudinal data under the **Missing at Random (MAR)** assumption. The core model, **Bayesian Trees Mixed-Effects Model (BMTrees)**, extends **Mixed-Effects BART** by using **centralized Dirichlet Process (CDP) Normal Mixture priors**, so that the model accommodates non-normal random effects and errors, reduces sensitivity to model misspecification, and represents complex relationships in longitudinal data.

### Features:
- **BMTrees Prediction**: Predicts longitudinal outcomes based on mixed-effects models.
- **Sequential Imputation**: Imputes missing covariates and outcomes in longitudinal datasets, with configurable priors for random effects and errors.
- **MCMC sampling**: Implemented in **C++**.
- **Integration with mixedBART**: Includes **mixedBART** as a baseline model.

### Key Functionalities:
- **BMTrees_prediction**: Predicts longitudinal outcomes based on mixed-effects models.
- **sequential_imputation**: Imputes missing data sequentially in longitudinal datasets.

### License:
This package is licensed under the **GNU General Public License version 2 (GPL-2)**. The core computations use code derived from the **BART3** package, originally developed by Rodney Sparapani, which is also under **GPL-2**.

### Known Issues:
- No significant issues. For more details on potential limitations, see the documentation.
