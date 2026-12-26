"""Start the local file-selection interface."""
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
import webbrowser

from doqsh.audit_model import save


def main():
    root = tk.Tk()
    root.title("QSAR-Inspector · Local model audit")
    box = ttk.Frame(root, padding=22)
    box.pack(fill="both", expand=True)
    ttk.Label(box, text="QSAR-Inspector", font=("Segoe UI", 20)).grid(sticky="w")
    ttk.Label(box, text="Review the splits and existing predictions of a regression model. Files stay on this computer.").grid(columnspan=3, sticky="w", pady=8)
    paths = []
    for i, title in enumerate(("Data and prediction CSV file", "Model file", "Model card JSON (optional)"), 2):
        var = tk.StringVar()
        paths.append(var)
        ttk.Label(box, text=title).grid(row=i, column=0, sticky="w")
        ttk.Entry(box, textvariable=var, width=48).grid(row=i, column=1, padx=6)
        def choose(v=var):
            selected = filedialog.askopenfilename(parent=root)
            if selected:
                v.set(selected)
        ttk.Button(box, text="Choose file", command=choose).grid(row=i, column=2)
    def run():
        data, model, meta = (p.get().strip() for p in paths)
        if not data or not model:
            messagebox.showerror("Missing file", "Choose the CSV and model files.")
            return
        folder = filedialog.askdirectory(title="Choose the folder to save the report in")
        if folder:
            try:
                path = save(data, model, meta or None, Path(folder)/datetime.now().strftime("qsar-%Y%m%d-%H%M%S-%f"))
                webbrowser.open(path.resolve().as_uri())
                messagebox.showinfo("Report saved", str(path))
            except (ValueError, OSError, ArithmeticError) as exc:
                messagebox.showerror("The audit could not be completed", str(exc))
    ttk.Button(box, text="Create audit report", command=run).grid(columnspan=3, sticky="e", pady=14)
    root.mainloop()


if __name__ == "__main__":
    main()
