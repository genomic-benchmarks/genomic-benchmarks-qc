"""Local desktop front end for gb-qc. The CLI owns validation, analysis and reporting."""

import csv
import gzip
import os
import queue
import re
import shutil
import signal
import subprocess
import sys
import threading
import webbrowser
from pathlib import Path

from genomic_benchmarks_qc import __version__
from genomic_benchmarks_qc.report.utils import LOGO_BASE64
from genomic_benchmarks_qc.utils.naming import CLASS_SUBDIR, HTML_REPORT_FILE, SPLIT_SUBDIR

try:
    import tkinter as tk
    from tkinter import filedialog, font, messagebox, ttk
    from tkinter.scrolledtext import ScrolledText
except ImportError:  # Some Python distributions package Tk separately.
    tk = None

_CLASSES = 'evaluate-classes'
_SPLITS = 'evaluate-splits'
_INPUTS = {
    _CLASSES: {'input': 'Dataset files'},
    _SPLITS: {'train-input': 'Training files', 'test-input': 'Test files'},
}
# Keep this small enough to load without importing the CLI's scientific stack.
# tests/test_gui.py checks both the options and their defaults against Typer.
_COMMON = {
    'sequence-column': 'sequence', 'log-level': 'INFO', 'log-file': '',
    'out-folder': str(Path('~') / 'gb-qc-results'),
}
_DEFAULTS = {
    _CLASSES: {**_COMMON, 'label-column': 'label', 'label-list': 'infer', 'regression': False,
               'min-coverage': '0.25', 'end-position': '', 'plot-type': 'boxen'},
    _SPLITS: {**_COMMON, 'similarity-threshold': '90', 'threads': '', 'split-memory-limit': '',
              'keep-tmp-files': False},
}
_REPORTS = {_CLASSES: ('html', 'simple', 'json'), _SPLITS: ('html', 'simple')}
_LOG_LEVELS = ('DEBUG', 'INFO', 'WARNING', 'ERROR', 'CRITICAL')
_PLOTS = ('boxen', 'violin')
_BLUE = '#1f63bd'
_MUTED = '#52637a'
_BORDER = '#ccd7e6'
_GROUND = '#f3f6fb'


def _header(path):
    """Offer column names without loading a dataset or importing pandas."""
    name = path.lower().removesuffix('.gz')
    if not name.endswith(('.csv', '.tsv')):
        return []
    opener = gzip.open if path.lower().endswith('.gz') else open
    try:
        with opener(path, 'rt', encoding='utf-8-sig', newline='') as stream:
            line = stream.readline(65536)
            return next(csv.reader([line], delimiter='\t' if name.endswith('.tsv') else ','))
    except (OSError, EOFError, UnicodeError, csv.Error):
        return []  # Only suggestions. Leave input errors to gb-qc.


def _arguments(command, inputs, fields, reports):
    """Make an argument vector, never a shell command. Repeat flags as the CLI expects."""
    args = [command]
    for key, title in _INPUTS[command].items():
        if not inputs[key]:
            raise ValueError(f'Choose at least one file under "{title}".')
        for path in inputs[key]:
            args.extend([f'--{key}', path])
    if not reports:
        raise ValueError('Select at least one report format.')
    for report in reports:
        args.extend(['--report-types', report])
    for key, value in fields.items():
        flag = f'--{key}'
        if isinstance(value, bool):
            if value:
                args.append(flag)
        elif key in ('sequence-column', 'label-list'):
            try:
                names = next(csv.reader([value], skipinitialspace=True, strict=True))
            except csv.Error as exc:
                raise ValueError(f'Check the quotes in {flag}.') from exc
            if not names or not all(names):
                raise ValueError(f'Enter comma-separated names for {flag}.')
            for name in names:
                args.extend([flag, name])
        elif value.strip():
            args.extend([flag, value])
        elif key in ('label-column', 'out-folder'):
            raise ValueError(f'Enter a value for {flag}.')
    return args


def _snapshot(folder):
    """Only consider gb-qc reports at the comparison level in this analysis tree."""
    return {p: p.stat().st_mtime_ns for p in folder.glob(f'*/*/{HTML_REPORT_FILE}') if p.is_file()}


def _style():
    style = ttk.Style()
    style.theme_use('clam')
    family = font.nametofont('TkDefaultFont').actual('family')
    available = set(font.families())
    family = next((f for f in ('Segoe UI', 'Helvetica Neue', 'Noto Sans', 'DejaVu Sans')
                   if f in available), family)
    for name in ('TkDefaultFont', 'TkTextFont', 'TkMenuFont'):
        font.nametofont(name).configure(family=family, size=10)
    style.configure('.', background='white', foreground='#16263c', bordercolor=_BORDER,
                    lightcolor='white', darkcolor='white', focuscolor=_BLUE)
    style.configure('Ground.TFrame', background=_GROUND)
    style.configure('Title.TLabel', font=(family, 14, 'bold'))
    style.configure('Hint.TLabel', foreground=_MUTED, font=(family, 9))
    style.configure('TButton', padding=(10, 5), width=0, font=(family, 10, 'bold'))
    style.map('TButton', background=[('active', '#eaf2fd')], foreground=[('disabled', '#8996a9')])
    style.configure('Primary.TButton', background=_BLUE, foreground='white',
                    bordercolor=_BLUE, lightcolor=_BLUE, darkcolor=_BLUE, padding=(18, 9))
    style.map('Primary.TButton', background=[('active', '#154e9a')])
    style.configure('Toolbutton', background=_GROUND, foreground=_MUTED,
                    padding=(15, 10), font=(family, 10, 'bold'))
    style.map('Toolbutton', background=[('selected', '#e5f0ff'), ('active', '#eaf2fd')],
              foreground=[('selected', _BLUE)], relief=[('selected', 'flat')])
    for widget in ('TEntry', 'TCombobox'):
        style.configure(widget, padding=5)
        style.map(widget, fieldbackground=[('disabled', _GROUND), ('readonly', 'white')],
                  bordercolor=[('focus', _BLUE)])
    style.configure('TSeparator', background='#dce5ef')
    style.map('TCheckbutton', indicatorbackground=[('selected', _BLUE)],
              indicatorforeground=[('selected', 'white')])
    style.configure('Treeview', rowheight=font.nametofont('TkDefaultFont').metrics('linespace') + 8)
    style.map('Treeview', background=[('selected', '#dceaff')],
              foreground=[('selected', '#143966')])
    style.configure('TProgressbar', background=_BLUE)


class _Form:
    """One form per command, so switching analyses preserves the other one's inputs."""

    def __init__(self, parent, command, run):
        self.command = command
        self.frame = ttk.Frame(parent, style='Ground.TFrame')
        self.frame.columnconfigure(0, weight=3, uniform='panel')
        self.frame.columnconfigure(1, weight=2, uniform='panel')
        self.frame.rowconfigure(0, weight=1)
        self.files, self.fields, self.reports = {}, {}, {}
        self.defaults = _DEFAULTS[command]
        data = ttk.Frame(self.frame, padding=(20, 16))
        data.grid(row=0, column=0, sticky='nsew', padx=(18, 8), pady=14)
        settings = ttk.Frame(self.frame, padding=(20, 16))
        settings.grid(row=0, column=1, sticky='nsew', padx=(8, 18), pady=14)
        is_class = command == _CLASSES
        ttk.Label(data, text='Input data', style='Title.TLabel').pack(anchor='w')
        ttk.Label(data, style='Hint.TLabel',
                  text='CSV, TSV or FASTA files, including .gz').pack(anchor='w', pady=(3, 0))
        for key, title in _INPUTS[command].items():
            self._file_list(data, key, title, 3 if is_class else 1)

        self.columns = ttk.Frame(data)
        self.columns.pack(fill='x', pady=(12, 0))
        self._field(self.columns, 'sequence-column', 'Sequence columns', editable=True)
        if is_class:
            self._field(self.columns, 'label-column', 'Label column', editable=True)
            self._field(self.columns, 'label-list', 'Class labels')
            self._check(self.columns, 'regression', 'Split numeric labels at the median',
                        self._update_columns)
        self.hint = ttk.Label(data, style='Hint.TLabel')
        self.hint.pack(anchor='w', pady=(6, 0))
        self._update_columns()

        ttk.Label(settings, text='Parameters', style='Title.TLabel').pack(anchor='w', pady=(0, 7))
        if is_class:
            self._field(settings, 'min-coverage', 'Min. coverage (0-1)')
            self._field(settings, 'end-position', 'End position')
            self._field(settings, 'plot-type', 'Plot type', _PLOTS)
            note = 'Leave end position blank to use the full supported range.'
        else:
            self._field(settings, 'similarity-threshold', 'Similarity (%)')
            self._field(settings, 'threads', 'Threads')
            self._field(settings, 'split-memory-limit', 'Memory limit')
            self._check(settings, 'keep-tmp-files', 'Keep temporary files')
            note = 'Blank uses MMseqs2 defaults. Memory limits can include a unit, e.g. 10G.'
        ttk.Label(settings, text=note, style='Hint.TLabel', wraplength=286).pack(
            anchor='w', pady=(6, 0))
        ttk.Separator(settings).pack(fill='x', pady=17)
        ttk.Label(settings, text='Reports', style='Title.TLabel').pack(anchor='w')
        types = ttk.Frame(settings)
        types.pack(fill='x', pady=(10, 8))
        for key in _REPORTS[command]:
            label = 'CSV' if key == 'simple' else key.upper()
            self.reports[key] = tk.BooleanVar(value=key != 'json')
            ttk.Checkbutton(types, text=label, variable=self.reports[key]).pack(
                side='left', padx=(0, 12))
        self._field(settings, 'log-level', 'Log level', _LOG_LEVELS)
        self._path(settings, 'log-file', 'Log file (optional)', filedialog.asksaveasfilename)

        footer = ttk.Frame(self.frame, padding=(20, 12))
        footer.grid(row=1, column=0, columnspan=2, sticky='ew')
        ttk.Button(footer, text='Run analysis', style='Primary.TButton',
                   command=lambda: run(self)).pack(side='right', padx=(24, 0))
        self._path(footer, 'out-folder', 'Output folder', filedialog.askdirectory)

    def _file_list(self, parent, key, title, height):
        bar = ttk.Frame(parent)
        bar.pack(fill='x', pady=(14, 5))
        ttk.Label(bar, text=title).pack(side='left')
        box = ttk.Frame(parent)
        box.pack(fill='both', expand=True)
        tree = ttk.Treeview(box, columns=('file', 'folder'), show='', height=height)
        tree.column('file', width=235)
        tree.column('folder', width=175)
        scroll = ttk.Scrollbar(box, command=tree.yview)
        scroll.pack(side='right', fill='y')
        tree.configure(yscrollcommand=scroll.set)
        tree.pack(fill='both', expand=True)
        self.files[key] = tree

        def add():
            paths = filedialog.askopenfilenames(
                title=title, filetypes=[('Datasets', '*.csv *.tsv *.fa *.fasta *.gz'),
                                        ('All files', '*')])
            for path in paths:
                if not tree.exists(path):
                    file = Path(path)
                    folder = Path(*file.parent.parts[-2:])
                    tree.insert('', 'end', iid=path, values=(file.name, str(folder)))
            self._update_columns()

        def remove(event=None):
            tree.delete(*tree.selection())
            self._update_columns()

        ttk.Button(bar, text='Add files', command=add).pack(side='right')
        delete = ttk.Button(bar, text='Remove', command=remove, state='disabled')
        delete.pack(side='right', padx=6)
        tree.bind('<<TreeviewSelect>>', lambda e: delete.configure(
            state='normal' if tree.selection() else 'disabled'))
        tree.bind('<Delete>', remove)
        tree.bind('<BackSpace>', remove)

    def _field(self, parent, key, label, choices=(), editable=False):
        default = self.defaults[key]
        row = ttk.Frame(parent)
        row.pack(fill='x', pady=4)
        width = 17 if parent is self.columns else 18
        ttk.Label(row, text=label, width=width).pack(side='left')
        if choices or editable:
            field = ttk.Combobox(row, width=10, values=choices)
            field.set(default)
            if not editable:
                field.configure(state='readonly')
        else:
            field = ttk.Entry(row, width=10)
            field.insert(0, default)
        field.pack(side='left', fill='x', expand=True)
        self.fields[key] = field

    def _check(self, parent, key, label, command=None):
        self.fields[key] = tk.BooleanVar(value=self.defaults[key])
        ttk.Checkbutton(parent, text=label, variable=self.fields[key], command=command).pack(
            anchor='w', pady=(6, 0))

    def _path(self, parent, key, label, choose):
        if key == 'out-folder':
            ttk.Label(parent, text=label).pack(side='left', padx=(0, 12))
        else:
            ttk.Label(parent, text=label).pack(anchor='w', pady=(8, 4))
        row = ttk.Frame(parent)
        row.pack(fill='x', expand=key == 'out-folder')
        path = ttk.Entry(row, width=12)
        path.insert(0, self.defaults[key])
        path.pack(side='left', fill='x', expand=True)
        self.fields[key] = path

        def browse():
            selected = choose(title=label)
            if selected:
                path.delete(0, 'end')
                path.insert(0, selected)
                path.xview_moveto(1)

        ttk.Button(row, text='Browse', command=browse).pack(side='left', padx=(8, 0))

    def _update_columns(self):
        path = next((p for tree in self.files.values() for p in tree.get_children()), '')
        self.fasta = path.lower().removesuffix('.gz').endswith(('.fa', '.fasta'))
        if self.fasta:
            self.columns.pack_forget()
            hint = ('Use one FASTA file per class.' if self.command == _CLASSES
                    else 'FASTA files need no column names.')
        else:
            self.columns.pack(fill='x', pady=(12, 0), before=self.hint)
            names = _header(path)
            # The editable sequence field accepts a CSV list, even for TSV inputs.
            choices = ['"' + name.replace('"', '""') + '"' if ',' in name or '"' in name
                       else name for name in names]
            self.fields['sequence-column'].configure(values=choices)
            hint = 'Separate multiple sequence columns with commas.'
            if self.command == _CLASSES:
                self.fields['label-column'].configure(values=names)
                state = 'disabled' if self.fields['regression'].get() else 'normal'
                self.fields['label-list'].configure(state=state)
                hint = 'Separate columns or labels with commas. "infer" uses all labels.'
        self.hint.configure(text=hint)

    def invocation(self):
        """Read only the controls applicable to the selected inputs."""
        fields = {k: v.get() for k, v in self.fields.items()}
        if self.fasta:
            for key in ('sequence-column', 'label-column', 'label-list', 'regression'):
                fields.pop(key, None)
        elif fields.get('regression'):
            fields.pop('label-list')
        inputs = {k: tree.get_children() for k, tree in self.files.items()}
        reports = [k for k, v in self.reports.items() if v.get()]
        for key in ('out-folder', 'log-file'):
            if fields[key].strip():
                fields[key] = str(Path(fields[key]).expanduser().absolute())
        args = _arguments(self.command, inputs, fields, reports)
        return args, Path(fields['out-folder'])


def _read_log(process, events):
    """Drain the pipe off the Tk thread, with the exit code last."""
    with process.stdout:
        for line in process.stdout:
            events.put(re.sub(r'\x1b\[[0-9;]*m', '', line))  # MMseqs2 terminal colors
    events.put(process.wait())


def _window_icon(root, logo):
    """Center the DNA-shaped G from the report logo on a transparent square."""
    if (logo.width(), logo.height()) != (500, 176):
        return logo  # A replacement wordmark may have a different layout.
    icon = tk.PhotoImage(master=root, width=128, height=128)
    # The red dot extends above the 'e', and the 'b' starts below the helix.
    # Copy in three strips so neither letter leaks into the icon.
    for x, y, right, bottom in ((0, 0, 123, 72), (0, 72, 118, 110), (18, 110, 118, 120)):
        root.tk.call(icon, 'copy', logo, '-from', x, y, right, bottom, '-to', x + 3, y + 5)
    return icon


class _App:
    def __init__(self, root):
        self.root = root
        self.process = None
        root.title('Genomic Benchmarks QC')
        logo = tk.PhotoImage(master=root, data=LOGO_BASE64.split(',')[1])
        self.icon = _window_icon(root, logo)
        root.iconphoto(True, self.icon)
        root.protocol('WM_DELETE_WINDOW', self._close)
        _style()
        header = ttk.Frame(root, padding=(20, 8))
        header.pack(fill='x')
        self.logo = logo.subsample(3)
        ttk.Label(header, image=self.logo).pack(side='left')
        ttk.Label(header, text=f'v{__version__}', style='Hint.TLabel').pack(side='left', padx=12)
        self.mode = tk.StringVar(value=_CLASSES)
        self.tabs = []
        pages = ttk.Frame(root)
        pages.pack(fill='both', expand=True)
        pages.rowconfigure(0, weight=1)
        pages.columnconfigure(0, weight=1)
        self.forms = {}
        for command, label in [(_SPLITS, 'Train/test leakage'), (_CLASSES, 'Compare classes')]:
            form = _Form(pages, command, self._start)
            form.frame.grid(row=0, column=0, sticky='nsew')
            self.forms[command] = form
            tab = ttk.Radiobutton(header, text=label, style='Toolbutton', variable=self.mode,
                                  value=command, command=self._show_form)
            tab.pack(side='right', padx=2)
            self.tabs.append(tab)

        self.results = ttk.Frame(pages, padding=22)
        self.title = ttk.Label(self.results, style='Title.TLabel')
        self.title.pack(anchor='w')
        self.progress = ttk.Progressbar(self.results, mode='indeterminate')
        self.progress.pack(fill='x', pady=(12, 0))
        self.log = ScrolledText(self.results, height=8, width=50, wrap='word', state='disabled',
                                relief='flat', background=_GROUND, foreground='#253955',
                                padx=12, pady=10, font='TkFixedFont')
        self.log.pack(fill='both', expand=True, pady=14)
        self.actions = ttk.Frame(self.results)
        self.actions.pack(fill='x')
        self.action = ttk.Button(self.actions, text='Cancel', command=self._cancel)
        self.action.pack(side='right')
        self.picker = ttk.Combobox(self.actions, state='readonly')
        self.open_button = ttk.Button(self.actions, text='Open report', command=self._open,
                                      style='Primary.TButton')
        self.folder_button = ttk.Button(self.actions, text='Open folder', command=self._folder)
        root.update_idletasks()
        root.minsize(root.winfo_reqwidth(), root.winfo_reqheight())
        self._show_form()

    def _show_form(self):
        for command, form in self.forms.items():
            if command == self.mode.get():
                form.frame.grid()
            else:
                form.frame.grid_remove()

    def _start(self, form):
        if self.process is not None:
            return
        try:
            args, self.output = form.invocation()
            self.tree = self.output / (CLASS_SUBDIR if form.command == _CLASSES else SPLIT_SUBDIR)
            if form.command == _SPLITS and not shutil.which('mmseqs'):
                raise ValueError('Train/test leakage requires MMseqs2. Add mmseqs to PATH '
                                 'and reopen the app. Class comparisons work without it.')
            self.html = form.reports['html'].get()
            self.before = _snapshot(self.tree) if self.html else {}
            if self.tree.is_dir() and any(self.tree.iterdir()) and not messagebox.askokcancel(
                    'Reuse output folder?', 'Matching reports in this folder will be replaced. '
                    'Choose Cancel to select a different output folder.'):
                return
            self.process = subprocess.Popen(
                [sys.executable, '-u', '-m', 'genomic_benchmarks_qc.cli', *args],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                encoding='utf-8', errors='replace', start_new_session=os.name == 'posix',
                env={**os.environ, 'PYTHONIOENCODING': 'utf-8', 'MPLBACKEND': 'Agg'},
            )
        except (ValueError, RuntimeError, OSError) as exc:
            messagebox.showerror('Cannot start analysis', str(exc))
            return
        form.frame.grid_remove()
        self.cancelled = False
        for tab in self.tabs:
            tab.configure(state='disabled')
        self.results.grid(row=0, column=0, sticky='nsew')
        self.title.configure(text='Running analysis')
        self.progress.configure(mode='indeterminate', value=0)
        self.progress.start()
        self.action.configure(text='Cancel', command=self._cancel)
        self.log.configure(state='normal')
        self.log.delete('1.0', 'end')
        self.log.insert('end', f'Output folder   {self.output}\n\n')
        self.log.configure(state='disabled')
        self.events = queue.Queue(maxsize=256)
        threading.Thread(target=_read_log, args=(self.process, self.events), daemon=True).start()
        self.root.after(80, self._poll)

    def _poll(self):
        self.log.configure(state='normal')
        code = None
        for _ in range(256):
            try:
                event = self.events.get_nowait()
            except queue.Empty:
                break
            if isinstance(event, int):
                code = event
                break
            self.log.insert('end', event)
        self.log.delete('1.0', 'end - 501 lines')
        self.log.see('end')
        self.log.configure(state='disabled')
        if code is None:
            self.root.after(80, self._poll)
            return
        self.process = None
        self.progress.stop()
        self.progress.configure(mode='determinate', value=0 if code or self.cancelled else 100)
        self.action.configure(text='Back to setup', command=self._back, state='normal')
        if self.cancelled or code:
            self.title.configure(text='Analysis cancelled' if self.cancelled else 'Analysis failed')
            return
        self.title.configure(text='Analysis complete')
        self.folder_button.pack(side='right', padx=10)
        if not self.html:
            return
        try:
            reports = [p for p, stamp in _snapshot(self.tree).items()
                       if self.before.get(p) != stamp]
        except OSError as exc:
            messagebox.showerror('Cannot list reports', str(exc))
            return
        if not reports:
            self.title.configure(text='Finished without an HTML report. Check the log below.')
            return
        self.paths = sorted(reports)
        self.picker.configure(values=[str(p.relative_to(self.output)) for p in self.paths])
        self.picker.current(0)
        self.open_button.pack(side='right', padx=(10, 0))
        self.picker.pack(side='left', fill='x', expand=True)
        if len(reports) == 1:
            self._open()
        else:
            self.title.configure(text=f'Analysis complete. Choose from {len(reports)} reports.')

    def _open(self):
        path = self.paths[self.picker.current()]
        try:
            if path.is_file() and webbrowser.open(path.as_uri()):
                return
        except (OSError, webbrowser.Error):
            pass
        messagebox.showinfo('Open the report in your browser', str(path))

    def _folder(self):
        try:
            if sys.platform == 'win32':
                os.startfile(self.output)
            else:
                subprocess.Popen(['open' if sys.platform == 'darwin' else 'xdg-open', self.output])
        except OSError:
            messagebox.showinfo('Output folder', str(self.output))

    def _back(self):
        self.results.grid_remove()
        self._show_form()
        for widget in (self.picker, self.open_button, self.folder_button):
            widget.pack_forget()
        for tab in self.tabs:
            tab.configure(state='normal')

    def _cancel(self):
        if self.process is None or self.process.poll() is not None:
            return
        self.cancelled = True
        self.action.configure(state='disabled')
        self.title.configure(text='Stopping analysis')
        # Include the MMseqs2 subprocess, which can outlive the Python command.
        try:
            if os.name == 'posix':
                os.killpg(self.process.pid, signal.SIGTERM)
            else:
                subprocess.run(['taskkill', '/PID', str(self.process.pid), '/T', '/F'],
                               creationflags=subprocess.CREATE_NO_WINDOW)
        except OSError:
            self.process.terminate()

    def _close(self):
        if self.process is not None:
            if not messagebox.askyesno('Analysis running', 'Cancel the analysis and quit?'):
                return
            self._cancel()
        self.root.destroy()


def main():
    """Launch the optional desktop interface without changing the gb-qc CLI."""
    if tk is None:
        sys.exit('This Python needs Tkinter to run gb-qc-gui. On Debian/Ubuntu install python3-tk.')
    if sys.platform == 'win32':
        # Give the desktop app its own Windows taskbar group.
        from ctypes import windll

        windll.shell32.SetCurrentProcessExplicitAppUserModelID('GenomicBenchmarks.QC')
    try:
        root = tk.Tk(className='Gb-qc-gui')
    except tk.TclError as exc:
        sys.exit(f'gb-qc-gui needs a graphical desktop. {exc}')
    _App(root)
    root.mainloop()


if __name__ == '__main__':
    main()
