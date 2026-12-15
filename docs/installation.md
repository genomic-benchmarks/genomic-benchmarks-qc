# Installation

## Installing `gb-qc`

```bash
pip install genomic-benchmarks-qc
```

That is everything `evaluate-classes` needs. Python 3.12 or newer; tested on
3.12, 3.13 and 3.14. The scientific stack it depends on — NumPy, pandas,
matplotlib, seaborn, scikit-learn, SciPy, Biopython and Typer — comes in with it.

Check it landed:

```bash
gb-qc --help
```

You should see the two commands, `evaluate-classes` and `evaluate-splits`.

## Desktop interface

To open the desktop window, run this in the environment where you installed `gb-qc`.

```bash
gb-qc-gui
```

Choose **Compare classes** or **Train/test leakage**, then **Add files**.
The window accepts the same CSV, TSV and FASTA files as the CLI, including
gzip files. For tables, the column menus read the first file's header. You can
also type names. Separate multiple sequence columns or class labels with commas
and put double quotes around a name that contains a comma.

??? example "Where do the two enhancers CSV files go?"

    Both analyses use the same [enhancers example](examples/enhancers.md).
    Select a tab to see how to load the files.

    === "Compare classes"

        Add both files under **Dataset files**. The tool pools the rows and
        compares the two groups defined by the `label` column.

        ![Both enhancers CSV files in the dataset list, with sequence and label selected as the columns](assets/desktop-classes.webp){ .screenshot }

    === "Train/test leakage"

        Add `enhancers_train.csv` under **Training files** and `enhancers_test.csv`
        under **Test files**. MMseqs2 searches each test sequence against the
        training set.

        ![The training and test CSV files in separate lists with the default 90 percent similarity threshold](assets/desktop-splits.webp){ .screenshot }

Choose an output folder (the default is `~/gb-qc-results`) and click **Run analysis**.
The window runs the installed CLI locally and displays its log. A single HTML
report opens in your default browser. If the run produces several, choose one
and click **Open report**. **Open folder** also gives you the CSV and JSON files
you selected. Cancelling a run can leave partial files in that folder.

The window uses Python's Tkinter. Run `python -m tkinter` to check that it
opens a test window. Some Linux distributions package it separately, for
example as `python3-tk` on Debian and Ubuntu. The CLI works without Tkinter.
Train/test leakage needs MMseqs2 in either interface.

## MMseqs2, for the leakage check

`evaluate-splits` measures how much of your test set already appears in your
training set, and it does that with a similarity search rather than string
matching. That search is [MMseqs2](https://github.com/soedinglab/MMseqs2), which
is a separate binary: it is not a Python package and `pip` will not bring it in.
It has to be on your `PATH` under the name `mmseqs`.

Use a precompiled binary. MMseqs2 ships static builds for Linux and macOS, and
they are self-contained — pick the one for your machine from the
[installation guide](https://github.com/soedinglab/MMseqs2/wiki#installation),
unpack it, and put its `bin/` directory on your `PATH`.

Then confirm it:

```bash
mmseqs version
```

If that prints a version, `evaluate-splits` will find it. If it prints
`command not found`, see
[the troubleshooting entry](faq.md#mmseqs-command-not-found).

**`evaluate-classes` does not need MMseqs2.** If the class checks are all you
want, skip this section — nothing else in the tool touches it.

## Installing `gb-qc` from source

Back to the Python package — MMseqs2 is done with. To get the current `main`
rather than the last release:

```bash
pip install git+https://github.com/genomic-benchmarks/genomic-benchmarks-qc.git
```

For a checkout you intend to edit, the repository ships a conda environment with
the test and lint tooling in it:

```bash
git clone https://github.com/genomic-benchmarks/genomic-benchmarks-qc.git
cd genomic-benchmarks-qc
conda env create -f dev-requirements.yml
conda activate gb-qc-dev
pip install -e '.[develop]'
```

`CONTRIBUTING.md` covers the rest — running the tests, the lint rules, and how
the example reports are built.

## Next

- [The checks](guide/checks.md) — what the tool measures, and what to do about
  each flag
- [Eight worked examples](examples/index.md) with live reports, if you would
  rather see it working first
- [Troubleshooting](faq.md) — for when something does not behave
