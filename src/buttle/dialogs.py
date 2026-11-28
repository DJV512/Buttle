from tkinter import Tk, filedialog

def get_image_save_filename() -> str:
    root = Tk()
    root.withdraw()

    filename = filedialog.asksaveasfilename(
        title="Buttle - Save Image File Name",
        defaultextension=".png",
        filetypes=[("PNG image", "*.png"), ("TIF image", "*.tif")],
    )

    root.destroy()
    
    return filename


def get_detect_save_filename() -> str:
    root = Tk()
    root.withdraw()

    filename = filedialog.asksaveasfilename(
        title="Buttle - Save Ab Detection File Name",
        defaultextension=".txt",
        filetypes=[("TXT file", "*.txt")],
    )

    root.destroy()
    
    return filename


def get_open_filename() -> str:
    root = Tk()
    root.withdraw()

    filename = filedialog.askopenfilename(
        title="Buttle - Select input FASTA file",
        filetypes=[("FASTA file", "*.fasta *.fa *.fna"), ("TXT file", "*.txt"), ("SEQ file", "*.Seq *.seq"), ("All files", "*.*")],
    )

    root.destroy()
    
    return filename


def get_open_foldername() -> str:
    root = Tk()
    root.withdraw()

    directory = filedialog.askdirectory(
        title="Buttle - Select input folder containing FASTA files",
    )

    root.destroy()
    
    return directory


def get_text_save_filename() -> str:
    root = Tk()
    root.withdraw()

    filename = filedialog.asksaveasfilename(
        title="Buttle - Save Text File Name",
        defaultextension=".txt",
        filetypes=[("TXT file", "*.txt"), ("FASTA file", "*.fasta")],
    )

    root.destroy()
    
    return filename