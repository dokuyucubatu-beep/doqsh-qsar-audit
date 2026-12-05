"""Local one-button scientific audit. Tk is only imported when launching."""
def main():
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
    from concurrent.futures import ThreadPoolExecutor
    from datetime import datetime
    from pathlib import Path
    import webbrowser
    from . import audit,demo
    root=tk.Tk()
    root.title("DoQSh · Bilimsel model denetimi")
    box=ttk.Frame(root,padding=18); box.pack(fill="both",expand=True)
    ttk.Label(box,text="DoQSh",font=("Segoe UI",20)).grid(sticky="w")
    ttk.Label(box,text="Kendi modelinizi seçin veya alanları boş bırakıp ESOL örneğini çalıştırın.").grid(row=1,columnspan=3,sticky="w")
    fields=[]
    for i,label in enumerate(("Veri ve tahmin CSV","DoQSh model JSON","Model kartı (isteğe bağlı)","Eğitim tarifi (modelde yoksa)","Çıktı klasörü"),2):
        var=tk.StringVar(value=str(Path.home()/"Documents") if i==6 else "")
        fields.append(var)
        ttk.Label(box,text=label).grid(row=i,column=0,sticky="w")
        ttk.Entry(box,textvariable=var,width=55).grid(row=i,column=1,padx=6)
        def choose(v=var,folder=i==6):
            path=filedialog.askdirectory() if folder else filedialog.askopenfilename()
            if path:v.set(path)
        ttk.Button(box,text="Seç",command=choose).grid(row=i,column=2)
    state=tk.StringVar(value="Hazır")
    ttk.Label(box,textvariable=state).grid(row=8,columnspan=3,sticky="w")
    pool=ThreadPoolExecutor(max_workers=1)
    def run():
        data,model,card,recipe,folder=[v.get().strip() for v in fields]
        if bool(data)!=bool(model) or not folder or ((card or recipe) and not data):
            messagebox.showerror("Girdi eksik","Kendi denetiminiz için hem CSV hem model ve bir çıktı klasörü seçin.")
            return
        dest=Path(folder)/datetime.now().strftime("DoQSh-%Y%m%d-%H%M%S-%f")
        btn.state(["disabled"]);state.set("Denetim çalışıyor…")
        future=pool.submit(audit,data,model,metadata=card or None,training_recipe=recipe or None,output=dest) if data else pool.submit(demo,dest)
        def poll():
            if not future.done():
                root.after(150,poll);return
            btn.state(["!disabled"])
            try:
                path=future.result()
                state.set(str(path));webbrowser.open(path.resolve().as_uri())
            except Exception as e:
                state.set("Denetim tamamlanamadı.");messagebox.showerror("DoQSh",str(e))
        root.after(150,poll)
    btn=ttk.Button(box,text="Tüm analizleri çalıştır",command=run);btn.grid(row=7,columnspan=3,pady=12)
    try:root.mainloop()
    finally:pool.shutdown(wait=False)
