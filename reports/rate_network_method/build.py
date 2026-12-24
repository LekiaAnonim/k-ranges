"""Build the PDF of the rate network method (rate_network_method.tex) with the numbers of one run.

The script reads the files of step 4 in <results>/network (blocks.csv, values.csv, skipped_files.csv,
left_out_values.csv, published_outside.csv), solves the network again from the study files for the H + O2 example
(minimal/priors.py, network_solution), writes numbers.tex with one LaTeX macro for each number, and runs latexmk.
Thus no number of the PDF is typed by hand, except the verification results of section 11, which name their source.

Run (from k_ranges, in the ratecamp environment, with a job that has parameters.rate_network: true):
    K_RANGES_JOB=minimal/jobs/physical_gri_laptop.yaml python -m reports.rate_network_method.build
"""
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
KEY = "H + O2 <=> O + OH"
GAS_CONSTANT_KCAL = 1.987204e-3


def macro(name, value):
    return f"\\newcommand{{\\{name}}}{{{value}}}\n"


def main():
    from minimal import core, priors, rate_network
    from minimal import parameter_space as space
    folder = space.NETWORK_OUT
    blocks = pd.read_csv(folder / "blocks.csv")
    values = pd.read_csv(folder / "values.csv")
    skipped = pd.read_csv(folder / "skipped_files.csv")
    left_out = pd.read_csv(folder / "left_out_values.csv")
    outside = pd.read_csv(folder / "published_outside.csv")

    used = blocks[blocks["values"] > 0]
    files = {f for text in blocks.files for f in text.split()}
    adjustments = int(np.round(np.log(used.uncertainty_factor) / np.log(rate_network.OFFENDER_STEP)).sum())
    anchors = np.sort(values.anchor_K.unique())
    low_window, high_window = space.network_window(anchors)
    reasons = left_out.reason.str.replace(r":.*", "", regex=True).value_counts()

    network, solved_anchors = priors.network_solution()
    assert np.allclose(solved_anchors, anchors)
    assert np.allclose(network.value[network.covered],
                       values[values.covered].value.to_numpy(), atol=1e-5), "the solution differs from values.csv"
    index = network.index(KEY, "ln k")
    slope = {}
    for a, b in ((0, 1), (1, 2)):
        f = GAS_CONSTANT_KCAL / (1 / anchors[a] - 1 / anchors[b])
        c = np.zeros(3)
        c[b], c[a] = 1.0, -1.0
        sub = network.covariance[np.ix_(index, index)]
        slope[(a, b)] = (f, f * c @ network.value[index], 2 * f * np.sqrt(c @ sub @ c))
    sd = np.sqrt(np.diag(network.covariance))[index]
    correlation = network.covariance[index[1], index[2]] / (sd[1] * sd[2])

    text = "% written by build.py; do not edit\n"
    text += macro("NFiles", len(files)) + macro("NSkipped", len(skipped)) + macro("NBlocks", len(blocks))
    text += macro("NUsed", len(used)) + macro("NRates", used.groupby(["key", "kind"]).ngroups)
    text += macro("NValues", int(used["values"].sum())) + macro("NLeftOut", len(left_out))
    text += macro("NScreen", int(reasons.get("screen", 0))) + macro("NWindow", int(reasons.get("outside the window", 0)))
    text += macro("NInput", int(reasons.get("left out in the input file", 0)))
    text += macro("NOffenders", int((used.uncertainty_factor > 1).sum()))
    text += macro("LargestFactor", f"{used.uncertainty_factor.max():.2f}")
    largest = used.loc[used.uncertainty_factor.idxmax()]
    text += macro("LargestFactorSource", largest.source)
    kind = "a theory calculation" if largest["class"] == "theory" else "an experiment"
    reaction = largest.key.split(" <=> ")[0].replace("O2", "O$_2$").replace("H2", "H$_2$")
    text += macro("LargestFactorWhat", f"{kind} of {reaction}")
    text += macro("NAdjustments", adjustments)
    text += macro("NCovered", int(values.covered.sum())) + macro("NOutside", len(outside))
    text += macro("AnchorOne", f"{anchors[0]:.0f}") + macro("AnchorTwo", f"{anchors[1]:.2f}")
    text += macro("AnchorThree", f"{anchors[2]:.0f}")
    text += macro("WindowLow", f"{low_window:.0f}") + macro("WindowHigh", f"{high_window:.0f}")
    for name, j in (("One", 0), ("Two", 1), ("Three", 2)):
        text += macro(f"HOValue{name}", f"{network.value[index[j]]:.3f}") + macro(f"HOSigma{name}", f"{sd[j]:.4f}")
    text += macro("HOFactorLow", f"{slope[(0, 1)][0]:.4f}") + macro("HOFactorHigh", f"{slope[(1, 2)][0]:.4f}")
    text += macro("HOEaLow", f"{slope[(0, 1)][1]:.2f}") + macro("HOEaLowHalf", f"{slope[(0, 1)][2]:.2f}")
    text += macro("HOEaHigh", f"{slope[(1, 2)][1]:.2f}") + macro("HOEaHighHalf", f"{slope[(1, 2)][2]:.2f}")
    text += macro("HOCorrelation", f"{correlation:.3f}")
    text += macro("HOEaHighIndependent",
                  f"{2 * slope[(1, 2)][0] * np.sqrt(sd[1] ** 2 + sd[2] ** 2):.2f}")
    text += macro("WeakSigma", f"{rate_network.WEAK_SIGMA:g}") + macro("OffenderStep", f"{rate_network.OFFENDER_STEP:g}")
    text += macro("MostAdjustments", f"{rate_network.MOST_ADJUSTMENTS:,}".replace(",", "{,}"))
    text += macro("Sigmas", f"{space.NETWORK_SIGMAS:g}")
    (HERE / "numbers.tex").write_text(text)

    figure = HERE.parent.parent / "figures" / "h_o2_slope_provenance.pdf"
    shutil.copy(figure, HERE / figure.name)
    subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-quiet", "rate_network_method.tex"], cwd=HERE,
                   check=True)
    print(f"wrote {HERE / 'rate_network_method.pdf'}")


if __name__ == "__main__":
    main()
