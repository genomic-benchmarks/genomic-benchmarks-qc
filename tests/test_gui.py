"""Desktop controls and the options they send to the existing Typer commands."""

import gzip
import time
from unittest.mock import Mock

import pytest
from typer.main import get_command

from genomic_benchmarks_qc import cli, gui

COMMANDS = get_command(cli.app).commands


@pytest.mark.parametrize('name', sorted(COMMANDS))
def test_options_and_defaults_follow_the_cli(name):
    """Catch CLI changes without importing the scientific stack at desktop startup."""
    command = COMMANDS[name]
    fields = gui._DEFAULTS[name]
    keys = set(gui._INPUTS[name]) | set(fields) | {'report-types'}
    assert {'--' + key for key in keys} == {param.opts[0] for param in command.params}

    inputs = {key: ['example.csv'] for key in gui._INPUTS[name]}
    reports = [report for report in gui._REPORTS[name] if report != 'json']
    args = gui._arguments(name, inputs, fields, reports)
    required = [part for key in inputs for part in ('--' + key, 'example.csv')]
    # Desktop launchers have no predictable working directory.
    expected = command.make_context(name, required).params
    expected['out_folder'] = fields['out-folder']
    assert command.make_context(name, args[1:]).params == expected


def test_all_choices_are_available():
    assert set(gui._PLOTS) == set(cli.VALID_PLOT_TYPES)
    assert set(gui._LOG_LEVELS) == set(cli.VALID_LOG_LEVELS)
    assert set(gui._REPORTS[gui._CLASSES]) == set(cli.CLASSES_REPORT_TYPES)
    assert set(gui._REPORTS[gui._SPLITS]) == set(cli.SPLITS_REPORT_TYPES)


def test_repeated_values_and_paths_are_separate_arguments():
    files = ['first file.csv', "it's $5 (copy).csv"]
    args = gui._arguments(gui._CLASSES, {'input': files}, {
        'sequence-column': 'left, "right, end"', 'label-list': 'a, b',
        'end-position': '42', 'log-file': 'my log', 'regression': False,
    }, ['simple', 'json'])
    params = COMMANDS[gui._CLASSES].make_context(args[0], args[1:]).params
    assert list(params['input']) == files
    assert list(params['sequence_column']) == ['left', 'right, end']
    assert list(params['label_list']) == ['a', 'b']
    assert list(params['report_types']) == ['simple', 'json']
    assert params['end_position'] == 42
    assert params['log_file'] == 'my log'
    assert '--regression' not in args


def test_split_inputs_and_options():
    args = gui._arguments(gui._SPLITS, {
        'train-input': ['a.fa', 'b.fa.gz'], 'test-input': ['c.fasta'],
    }, {'threads': '2', 'similarity-threshold': '85.5', 'split-memory-limit': '8G',
        'keep-tmp-files': True, 'log-file': ''}, ['html'])
    params = COMMANDS[gui._SPLITS].make_context(args[0], args[1:]).params
    assert list(params['train_input']) == ['a.fa', 'b.fa.gz']
    assert list(params['test_input']) == ['c.fasta']
    assert params['threads'] == 2
    assert params['similarity_threshold'] == 85.5
    assert params['split_memory_limit'] == '8G'
    assert params['keep_tmp_files'] is True
    assert '--log-file' not in args


def test_missing_inputs_and_incomplete_settings():
    with pytest.raises(ValueError, match='Test files'):
        gui._arguments(gui._SPLITS, {'train-input': ['x.csv'], 'test-input': []}, {}, ['html'])
    with pytest.raises(ValueError, match='report format'):
        gui._arguments(gui._CLASSES, {'input': ['x.csv']}, {}, [])
    for key, value in [('sequence-column', 'col,'), ('label-list', '"open'), ('out-folder', ' ')]:
        with pytest.raises(ValueError, match=key):
            gui._arguments(gui._CLASSES, {'input': ['x.csv']}, {key: value}, ['html'])


def test_column_suggestions_are_optional(tmp_path):
    path = tmp_path / 'data.tsv.gz'
    with gzip.open(path, 'wt', encoding='utf-8-sig') as handle:
        handle.write('left\tright\tlabel\n')
    assert gui._header(str(path)) == ['left', 'right', 'label']
    path.write_bytes(b'broken gzip')
    assert gui._header(str(path)) == []
    path = tmp_path / 'data.csv'
    path.write_text('"field, one",label\n')
    assert gui._header(str(path)) == ['field, one', 'label']
    assert gui._header('data.fa.gz') == []


@pytest.fixture
def desktop():
    """Only these widget tests need a display. Use xvfb-run on headless Linux."""
    if gui.tk is None:
        pytest.skip('Python was built without Tk')
    try:
        root = gui.tk.Tk()
    except gui.tk.TclError as exc:
        pytest.skip(f'No desktop available: {exc}')
    try:
        root.withdraw()
        root.iconphoto = Mock(wraps=root.iconphoto)
        yield gui._App(root)
    finally:
        root.destroy()


def test_window_icon_is_the_default_for_new_windows(desktop):
    icon = desktop.icon
    desktop.root.iconphoto.assert_called_once_with(True, icon)
    assert icon.width() == icon.height()
    assert icon.transparency_get(0, 0)
    assert any(not icon.transparency_get(x, icon.height() // 2) for x in range(icon.width()))


def test_form_controls_and_fasta(desktop):
    for name, form in desktop.forms.items():
        assert {k: v.get() for k, v in form.fields.items()} == gui._DEFAULTS[name]
        assert set(form.files) == set(gui._INPUTS[name])
        assert [k for k, v in form.reports.items() if v.get()] == ['html', 'simple']
    form = desktop.forms[gui._CLASSES]
    form.files['input'].insert('', 'end', iid='a.fa.gz')
    form.files['input'].insert('', 'end', iid='b.fasta')
    form._update_columns()
    args, _ = form.invocation()
    assert '--sequence-column' not in args
    assert '--label-column' not in args


def test_only_new_html_from_a_successful_run_opens(desktop, tmp_path, monkeypatch):
    """Run the real CLI on a tiny local table, keeping the browser closed."""
    data = tmp_path / 'two classes.csv'
    data.write_text('sequence,label\nAACCGG,0\nTTGGAA,1\n')
    old = tmp_path / 'class' / 'sequence' / 'previous' / gui.HTML_REPORT_FILE
    old.parent.mkdir(parents=True)
    old.touch()
    form = desktop.forms[gui._CLASSES]
    form.files['input'].insert('', 'end', iid=str(data))
    folder = form.fields['out-folder']
    folder.delete(0, 'end')
    folder.insert(0, str(tmp_path))
    opened = []
    monkeypatch.setattr(gui.messagebox, 'askokcancel', lambda *args: True)
    monkeypatch.setattr(gui.messagebox, 'showerror', lambda *args: pytest.fail(str(args)))
    monkeypatch.setattr(gui.webbrowser, 'open', lambda uri: opened.append(uri) or True)
    desktop._start(form)
    deadline = time.monotonic() + 90
    while desktop.process is not None and time.monotonic() < deadline:
        desktop.root.update()
        time.sleep(0.01)
    report = tmp_path / 'class' / 'sequence' / '0_vs_1' / gui.HTML_REPORT_FILE
    assert opened == [report.as_uri()], desktop.log.get('1.0', 'end')
    assert report.is_file()
