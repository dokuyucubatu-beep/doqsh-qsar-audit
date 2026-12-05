"""Start the local Turkish file-selection interface."""
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
import webbrowser

from audit_model import save


def main():
    root = tk.Tk()
    root.title("QSAR-Inspector · Yerel model denetimi")
    box = ttk.Frame(root, padding=22)
    box.pack(fill="both", expand=True)
    ttk.Label(box, text="QSAR-Inspector", font=("Segoe UI", 20)).grid(sticky="w")
    ttk.Label(box, text="Regresyon modeline ait bölmeleri ve hazır tahminleri inceleyin. Dosyalar bu bilgisayarda kalır.").grid(columnspan=3, sticky="w", pady=8)
    paths = []
    for i, title in enumerate(("Veri ve tahmin CSV dosyası", "Model dosyası", "Model kartı JSON (isteğe bağlı)"), 2):
        var = tk.StringVar()
        paths.append(var)
        ttk.Label(box, text=title).grid(row=i, column=0, sticky="w")
        ttk.Entry(box, textvariable=var, width=48).grid(row=i, column=1, padx=6)
        def choose(v=var):
            selected = filedialog.askopenfilename(parent=root)
            if selected:
                v.set(selected)
        ttk.Button(box, text="Dosya seç", command=choose).grid(row=i, column=2)
    def run():
        data, model, meta = (p.get().strip() for p in paths)
        if not data or not model:
            messagebox.showerror("Eksik dosya", "CSV ve model dosyalarını seçin.")
            return
        folder = filedialog.askdirectory(title="Raporun kaydedileceği klasörü seçin")
        if folder:
            try:
                path = save(data, model, meta or None, Path(folder)/datetime.now().strftime("qsar-%Y%m%d-%H%M%S-%f"))
                webbrowser.open(path.resolve().as_uri())
                messagebox.showinfo("Rapor kaydedildi", str(path))
            except (ValueError, OSError, ArithmeticError) as exc:
                messagebox.showerror("Denetim tamamlanamadı", str(exc))
    ttk.Button(box, text="Denetim raporu oluştur", command=run).grid(columnspan=3, sticky="e", pady=14)
    root.mainloop()


if __name__ == "__main__":
    main()
