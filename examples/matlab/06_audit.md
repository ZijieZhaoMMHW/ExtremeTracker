# Where did the missing cell-days go?

[MATLAB examples](README.md) · [Full MATLAB code](../example_audit.m) · [Julia notebook](../../notebooks/06_validation_performance.ipynb)

The Pacific input contains 199,131 active cell-days. The retained overlap tracks contain 199,070. Check the assignment step and the duration filter separately.

Run the blocks in order from the repository root.

## Account for the difference

```matlab
setup_extremetracker
a = example_audit();
disp([sum(a.audit(:,1)) sum(a.retained) sum(a.removed)])
assert(all(a.audit(:,1)==a.audit(:,2)))
assert(~any(any(a.audit(:,3:6))))
```

![Daily assigned cells before duration filtering and cells removed by the five-day minimum during May and June 1997.](figures/06_audit.png)

Every eligible cell has exactly one owner before the duration filter. The orange bars sum to **61 cell-days** assigned to tracks lasting fewer than five days. This example admits one-cell patches, so every active input cell enters the audit.

| Columns | What to check |
|---|---|
| 1 and 2 | Expected and assigned cells for each day |
| 3 and 4 | Duplicate assignments within a track and between tracks |
| 5 and 6 | Missing cells and assignments outside the eligible patches |
| 7 | Active track count before duration filtering |

## Check reproducibility and time one run

```matlab
ref = load(fullfile('test','fixtures','case_pacific.mat'),'audit');
assert(isequal(a.audit,ref.audit))
timer = tic;
again = example_audit(false);
elapsed = toc(timer);
assert(isequal(a,again))
disp(elapsed)
```

This elapsed time includes loading the Pacific excerpt, running several tracking methods and checking their outputs. It varies by machine. Use the [performance notes](../../docs/performance.md) for the timing scope of the full record and the [validation report](../../docs/validation_report.md) for comparisons across languages.

[Compare the track identities](14_pacific.md) · [Run the full surface example](02_surface.md)
