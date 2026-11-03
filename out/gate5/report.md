# Gate 5 report: blind B-only tidal reconstruction

Cases: 48/48.  Null threshold A_thr = 5.101576e-11.

| # | Criterion | Threshold | Measured | Result |
|---|---|---|---|---|
| G5.1 | blind file key set and AST scan | exact keys {id,d,d0,v0,dt,mu}; no source symbols | schema checked at load; AST checked by pytest | PASS |
| G5.2 | null sensitivity | A_thr < 0.02 | A_thr=5.101576e-11 | PASS |
| G5.3 | null false positives | <=1/16 and max null A < 0.05 | 1/16 exceed; max null A=5.157374e-11 | PASS |
| G5.4 | detection at gamma=0.25 | >=7/8 | 8/8 | PASS |
| G5.5 | detection at gamma=0.10 | >=6/8 | 8/8 | PASS |
| G5.6 | recovery bias at gamma=0.25 | [0.85, 1.15] | median A_rec/A_true=0.990711 | PASS |
| G5.7 | recovery bias at gamma=0.10 | [0.80, 1.20] | median A_rec/A_true=0.987665 | PASS |
| G5.8 | pooled linearity (gamma=0.10,0.25) | R2>0.95, slope in [0.85,1.15], abs(b)<0.02 | R2=0.998544, slope=0.987171, intercept=3.991003e-03 | PASS |
| G5.9 | seed variance at gamma=0.25 | CV < 0.20 | CV(A_rec/A_true)=0.018396 | PASS |
| G5.10 | no silent exclusion | 48/48 | 48/48 cases | PASS |

## Detection and recovery

| Set | Detected | Median A_rec/A_true |
|---|---:|---:|
| gamma=0.05 | 8/8 | 0.983491 |
| gamma=0.10 | 8/8 | 0.987665 |
| gamma=0.25 | 8/8 | 0.990711 |

Pooled fit: R2=0.998544, slope=0.987171, intercept=3.991003e-03.
Seed CV at gamma=0.25: 0.018396.

## Exploratory strong coupling (not pass criteria)

| gamma | n | median ratio | min | max |
|---:|---:|---:|---:|---:|
| 0.50 | 4 | 0.992135 | 0.987835 | 1.028509 |
| 1.00 | 4 | 0.982975 | 0.967084 | 1.006798 |

## Diagnostic: tensor-component error (not a pass criterion)

Gate 5's pre-registered target is the amplitude `A = ||T||_F`, not the individual tensor components.  This table reports the relative Frobenius error of the recovered 2x2 tensor, `||T_rec - T_true||_F / ||T_true||_F`, for transparency.  It is a diagnostic and was not used to pass or fail any criterion.

| gamma | n | median relative error | max relative error |
|---:|---:|---:|---:|
| 0.05 | 8 | 3.2514e-02 | 9.6102e-02 |
| 0.10 | 8 | 4.7034e-02 | 9.8339e-02 |
| 0.25 | 8 | 4.0845e-02 | 6.1392e-02 |
| 0.50 | 4 | 3.7049e-02 | 1.0843e-01 |
| 1.00 | 4 | 5.7029e-02 | 8.9353e-02 |

## Cases

| id | set | gamma | A_true | A_rec | ratio | detected |
|---|---|---:|---:|---:|---:|---|
| c000 | strong | 0.25 | 7.024419e-01 | 7.255878e-01 | 1.032951 | True |
| c001 | null | 0.00 | 0.000000e+00 | 2.152478e-11 | n/a | False |
| c002 | null | 0.00 | 0.000000e+00 | 3.687942e-11 | n/a | False |
| c003 | null | 0.00 | 0.000000e+00 | 1.829458e-11 | n/a | False |
| c004 | null | 0.00 | 0.000000e+00 | 2.155595e-11 | n/a | False |
| c005 | strong | 0.25 | 1.042345e+00 | 1.021762e+00 | 0.980253 | True |
| c006 | null | 0.00 | 0.000000e+00 | 3.238011e-11 | n/a | False |
| c007 | mid | 0.10 | 2.491590e-01 | 2.429626e-01 | 0.975131 | True |
| c008 | null | 0.00 | 0.000000e+00 | 3.525026e-11 | n/a | False |
| c009 | explore_0.5 | 0.50 | 2.292614e+00 | 2.264725e+00 | 0.987835 | True |
| c010 | mid | 0.10 | 3.895378e-01 | 3.860443e-01 | 0.991032 | True |
| c011 | strong | 0.25 | 1.134313e+00 | 1.149442e+00 | 1.013338 | True |
| c012 | weak | 0.05 | 1.286512e-01 | 1.267122e-01 | 0.984929 | True |
| c013 | strong | 0.25 | 9.262098e-01 | 9.002548e-01 | 0.971977 | True |
| c014 | explore_0.5 | 0.50 | 1.011956e+00 | 1.002107e+00 | 0.990268 | True |
| c015 | null | 0.00 | 0.000000e+00 | 5.157374e-11 | n/a | False |
| c016 | null | 0.00 | 0.000000e+00 | 3.479670e-11 | n/a | False |
| c017 | mid | 0.10 | 2.589012e-01 | 2.793075e-01 | 1.078819 | True |
| c018 | null | 0.00 | 0.000000e+00 | 2.165713e-11 | n/a | False |
| c019 | null | 0.00 | 0.000000e+00 | 5.082977e-11 | n/a | False |
| c020 | null | 0.00 | 0.000000e+00 | 3.018713e-11 | n/a | False |
| c021 | explore_0.5 | 0.50 | 2.519138e+00 | 2.590955e+00 | 1.028509 | True |
| c022 | mid | 0.10 | 4.841480e-01 | 4.797308e-01 | 0.990876 | True |
| c023 | explore_0.5 | 0.50 | 2.696150e+00 | 2.679981e+00 | 0.994003 | True |
| c024 | weak | 0.05 | 1.335385e-01 | 1.221116e-01 | 0.914430 | True |
| c025 | weak | 0.05 | 2.183116e-01 | 2.198782e-01 | 1.007176 | True |
| c026 | mid | 0.10 | 5.135875e-01 | 4.949209e-01 | 0.963655 | True |
| c027 | weak | 0.05 | 9.762463e-02 | 9.997177e-02 | 1.024042 | True |
| c028 | null | 0.00 | 0.000000e+00 | 2.234175e-11 | n/a | False |
| c029 | strong | 0.25 | 1.281427e+00 | 1.261756e+00 | 0.984649 | True |
| c030 | explore_1.0 | 1.00 | 5.546065e+00 | 5.363509e+00 | 0.967084 | True |
| c031 | mid | 0.10 | 4.279887e-01 | 4.267897e-01 | 0.997199 | True |
| c032 | explore_1.0 | 1.00 | 4.521053e+00 | 4.508103e+00 | 0.997136 | True |
| c033 | explore_1.0 | 1.00 | 3.959472e+00 | 3.835993e+00 | 0.968814 | True |
| c034 | weak | 0.05 | 2.108625e-01 | 2.070782e-01 | 0.982053 | True |
| c035 | null | 0.00 | 0.000000e+00 | 1.803034e-11 | n/a | False |
| c036 | mid | 0.10 | 5.311221e-01 | 5.216332e-01 | 0.982134 | True |
| c037 | explore_1.0 | 1.00 | 2.320218e+00 | 2.335991e+00 | 1.006798 | True |
| c038 | mid | 0.10 | 4.239907e-01 | 4.173990e-01 | 0.984453 | True |
| c039 | weak | 0.05 | 2.168820e-01 | 2.170992e-01 | 1.001002 | True |
| c040 | null | 0.00 | 0.000000e+00 | 2.810569e-11 | n/a | False |
| c041 | weak | 0.05 | 2.549893e-01 | 2.486790e-01 | 0.975253 | True |
| c042 | strong | 0.25 | 1.133379e+00 | 1.122870e+00 | 0.990727 | True |
| c043 | null | 0.00 | 0.000000e+00 | 3.245942e-11 | n/a | False |
| c044 | strong | 0.25 | 1.198045e+00 | 1.186896e+00 | 0.990694 | True |
| c045 | null | 0.00 | 0.000000e+00 | 1.836838e-11 | n/a | False |
| c046 | strong | 0.25 | 4.941238e-01 | 4.936585e-01 | 0.999058 | True |
| c047 | weak | 0.05 | 2.010347e-01 | 1.879614e-01 | 0.934970 | True |

This is a measurement of an external tidal tensor in a toy model.  It is not a detection of another universe and does not identify the origin of the field.
