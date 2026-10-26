<p align="center">
  <img src="docs/oomami-readme-logo.svg" width="320" alt="OOMAMI logo">
</p>

# OOMAMI

**Outcome-Oriented Modeling of Adaptive, Marker-Informed therapy**

OOMAMI is a Python toolkit for simulating and evaluating complex biomarker-driven adaptive cancer treatment strategies.

## Overview

OOMAMI models adaptive therapy as three interacting components:

- **Dynamics model**: How the tumor state evolves over time under treatment.
- **Biomarker measurement model**: How observable markers are generated from the latent tumor state, including measurement noise and bias.
- **Treatment rule**: How observed biomarkers are mapped to treatment decisions.

By separating these components, OOMAMI models how biomarker quality and decision rules influence outcomes across a range of biological assumptions and clinical scenarios.

## Status

Research prototype. 
