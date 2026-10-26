<p align="center">
  <img src="docs/oomami-readme-logo.svg" width="320" alt="OOMAMI logo">
</p>

# OOMAMI

**Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy**

OOMAMI is a Python toolkit for simulating and evaluating complex biomarker-driven adaptive cancer treatment strategies. It helps answer a practical question: given an imperfect biomarker and a therapy that adapts to it, what is the *pragmatic* effect on patient outcomes?

## Overview

OOMAMI models adaptive therapy as three interacting components:

- **Dynamics model**: How the tumor state evolves over time under treatment.
- **Biomarker measurement model**: How observable markers are generated from the latent tumor state, including measurement noise and bias.
- **Treatment rule**: How observed biomarkers are mapped to treatment decisions.

By separating these pieces, OOMAMI lets you explore how biomarker quality and decision rules influence outcomes across a range of biological assumptions and clinical scenarios.

## Status

Research prototype. The current framework models one biomarker measurement followed by one treatment decision. Sequential decision-making, including POMDP-based methods, is planned future work.
