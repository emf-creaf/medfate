# Computing time estimates

## About this vignette

The aim of this vignette is to provide users with a rough estimation of
computing times for simulation models included in package **medfate**.

The results presented here were obtained using **1 year of simulation**
with the **example data sets** on a laptop (32 GiB memory and Intel®
Core™ Ultra 9 185H × 22) with Ubuntu Linux OS 26.04.1 LTS.

## Table of computational times

Computational times were estimated using
[`system.time()`](https://rdrr.io/r/base/system.time.html), are in
**seconds** and are shown by package version.

| function | transpirationMode | soilDomains | rhizosphereOverlap | 5.2.0 | 5.3.0 |
|:---------|:------------------|:------------|:-------------------|------:|------:|
| spwb     | Granier           | buckets     | total              | 0.054 | 0.014 |
| spwb     | Granier           | single      | total              | 0.113 | 0.019 |
| spwb     | Granier           | dual        | total              | 0.125 | 0.020 |
| spwb     | Sperry            | buckets     | total              | 3.109 | 1.134 |
| spwb     | Sperry            | single      | total              | 3.096 | 1.163 |
| spwb     | Sperry            | dual        | total              | 3.084 | 1.168 |
| spwb     | Sureau            | buckets     | total              | 1.638 | 0.418 |
| spwb     | Sureau            | single      | total              | 1.679 | 0.435 |
| spwb     | Sureau            | dual        | total              | 1.694 | 0.434 |
| growth   | Granier           | buckets     | total              | 0.060 | 0.025 |
| growth   | Granier           | single      | total              | 0.102 | 0.031 |
| growth   | Granier           | dual        | total              | 0.124 | 0.033 |
| growth   | Sperry            | buckets     | total              | 5.167 | 2.417 |
| growth   | Sperry            | single      | total              | 5.057 | 2.415 |
| growth   | Sperry            | dual        | total              | 5.027 | 2.421 |
| growth   | Sureau            | buckets     | total              | 3.491 | 1.607 |
| growth   | Sureau            | single      | total              | 3.505 | 1.608 |
| growth   | Sureau            | dual        | total              | 3.534 | 1.606 |
| fordyn   | Granier           | buckets     | total              | 0.116 | 0.067 |
| fordyn   | Granier           | single      | total              | 0.145 | 0.064 |
| fordyn   | Granier           | dual        | total              | 0.162 | 0.064 |
| fordyn   | Sperry            | buckets     | total              | 5.075 | 2.453 |
| fordyn   | Sperry            | single      | total              | 5.102 | 2.450 |
| fordyn   | Sperry            | dual        | total              | 5.089 | 2.449 |
| fordyn   | Sureau            | buckets     | total              | 3.507 | 1.651 |
| fordyn   | Sureau            | single      | total              | 3.559 | 1.655 |
| fordyn   | Sureau            | dual        | total              | 3.584 | 1.651 |
