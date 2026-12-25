"""Local one-button scientific audit. Tk is only imported when launching."""
import argparse
import sys


def main(argv=None):
    # Arguments are handled before tkinter is imported so that --help never opens a window.
    argparse.ArgumentParser(prog="doqsh-gui", description="Open the DoQSh desktop window (a graphical display is required). "
                            "For command-line use run: doqsh audit --help").parse_args(argv)
    try:
        import tkinter as tk
        from tkinter import ttk, filedialog, messagebox
    except ImportError:
        sys.exit("doqsh-gui: error: tkinter is not available in this Python. Install a Python build with Tk, or use the 'doqsh' command.")
    try:
        root = tk.Tk()
    except tk.TclError as e:
        sys.exit(f"doqsh-gui: error: no graphical display available ({e}). Use the 'doqsh' command instead.")
    _run(root, tk, ttk, filedialog, messagebox)


def _run(root, tk, ttk, filedialog, messagebox):
    from concurrent.futures import ThreadPoolExecutor
    from datetime import datetime
    from pathlib import Path
    import webbrowser
    from . import audit,demo
    root.title("DoQSh · Scientific model audit")
    box=ttk.Frame(root,padding=18); box.pack(fill="both",expand=True)
    ttk.Label(box,text="DoQSh",font=("Segoe UI",20)).grid(sticky="w")
    ttk.Label(box,text="Choose your own model, or leave the fields empty to run the ESOL example.").grid(row=1,columnspan=3,sticky="w")
    fields=[]
    for i,label in enumerate(("Data and prediction CSV","DoQSh model JSON","Model card (optional)","Training recipe (if not in the model)","Output folder"),2):
        var=tk.StringVar(value=str(Path.home()/"Documents") if i==6 else "")
        fields.append(var)
        ttk.Label(box,text=label).grid(row=i,column=0,sticky="w")
        ttk.Entry(box,textvariable=var,width=55).grid(row=i,column=1,padx=6)
        def choose(v=var,folder=i==6):
            path=filedialog.askdirectory() if folder else filedialog.askopenfilename()
            if path:v.set(path)
        ttk.Button(box,text="Choose",command=choose).grid(row=i,column=2)
    state=tk.StringVar(value="Ready")
    ttk.Label(box,textvariable=state).grid(row=8,columnspan=3,sticky="w")
    pool=ThreadPoolExecutor(max_workers=1)
    def run():
        data,model,card,recipe,folder=[v.get().strip() for v in fields]
        if bool(data)!=bool(model) or not folder or ((card or recipe) and not data):
            messagebox.showerror("Missing input","For your own audit, choose both a CSV and a model, plus an output folder.")
            return
        dest=Path(folder)/datetime.now().strftime("DoQSh-%Y%m%d-%H%M%S-%f")
        btn.state(["disabled"]);state.set("Audit running…")
        future=pool.submit(audit,data,model,metadata=card or None,training_recipe=recipe or None,output=dest) if data else pool.submit(demo,dest)
        def poll():
            if not future.done():
                root.after(150,poll);return
            btn.state(["!disabled"])
            try:
                path=future.result()
                state.set(str(path))
                try:
                    webbrowser.open(path.resolve().as_uri())
                except Exception:
                    # The audit finished and the report is on disk. A browser
                    # that will not open is not a failed audit, and reporting it
                    # as one sent the user looking for a problem in their data.
                    state.set(f"{path} (open it yourself: no browser could be started)")
            except Exception as e:
                state.set("The audit could not be completed.");messagebox.showerror("DoQSh",str(e))
        root.after(150,poll)
    btn=ttk.Button(box,text="Run all analyses",command=run);btn.grid(row=7,columnspan=3,pady=12)
    try:root.mainloop()
    finally:pool.shutdown(wait=False)
