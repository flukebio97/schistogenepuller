"""
2026/10/12

Very basic GUI to retrieve multiple sequences from the Schistosoma mansoni proteome or transcriptome (local replacement for BioMart).

"""
# IMPORTS

import pandas as pd
import tkinter as tk
from tkinter import filedialog, messagebox
import os
from datetime import datetime

# Class definition

class fasta_scraper:

    def __init__ (self):

        # Root behaviour
        self.root = tk.Tk()
        self.root.title("Schistosoma mansoni sequence puller")

        self.root.geometry("600x600")
        self.root.configure(bg="#1e1e1e")

        # Globals

        self.home_fasta = "static/fasta"
        self.home_idx = "static/fasta"
        self.fasta_file = None
        self.stored_index = None
        self.gene_id_file = None
        self.gene_names = []
        self.output_file = None

        self.counts = {'genes': 0,
                       'transcripts':0}

        self.colours = {
                    'bg': '#1e1e1e',
                    'panel': '#242753', 
                    'info': '#713a6d',
                    'text': '#ffffff',
                    'muted': '#555485',
                    'yellow':  '#ffb65d',
                    'orange': '#ec7c67',
                    'red': '#b85271'
                }

        # Dropdown FASTA file select        
        database_opts = os.listdir('static/fasta')

        self.optdatabase = tk.StringVar(value="FASTA file")
        self.db_select = tk.OptionMenu(self.root, self.optdatabase, *database_opts)
        self.db_select.config(activebackground=self.colours['orange'], bg=self.colours['muted'], activeforeground=self.colours['text'], fg=self.colours['text'], relief=tk.FLAT)
        self.db_select.pack(padx=40, pady=20, fill =tk.X)

        # Sequence entry box
        self.gene_ids = tk.StringVar(value = 'Select text file with gene ids')
        self.genefile_select = tk.Button(self.root, text='Select gene ID file (.txt)', command = self.process_gene_list, bg=self.colours['muted'], fg=self.colours['text'], font=("Arial", 10, "bold"), relief=tk.FLAT)
        self.genefile_select.pack(padx=40, pady=5, fill =tk.X)

        # Go button
        # Run buttons
        self.run = tk.Button(self.root, text="Go", command = lambda: self.execute(), bg=self.colours['orange'], fg=self.colours['text'], font=("Arial", 10, "bold"), relief=tk.FLAT) 
        self.run.pack(padx=40, pady=10, side='top')

        # Main exe
        self.root.protocol("WM_DELETE_WINDOW", self.root.destroy)
        self.root.mainloop()


    def execute(self):
        self.output_file = f'outs/{datetime.today()}_{self.optdatabase.get()}'

        self.create_proteome_index()
        self.scrape_sequences()

        messagebox.showinfo(title = 'Complete', detail = f'Pull complete. \nRetrieved {self.counts["transcripts"]} sequences for {self.counts["genes"]} genes. \nOutput written to {self.output_file}')
    
    
    def process_gene_list (self):
        # Select .txt file with gene list and process
        
        self.gene_id_file = (filedialog.askopenfilename(title='Select .txt file with gene IDs'))

        if '.txt' not in str(self.gene_id_file):
            messagebox.showerror(title="File type error", message = 'Incorrect file type', detail= 'This import function only accepts .txt file types (case sensitive). Please check your file and ensure the correct input extension has been provided.')
        
        else:
        
            # Read list of genes to be filtered from the main proteome

            with open(self.gene_id_file, 'r') as genes:
                
                for gene in genes:
                    self.gene_names.append(gene.replace('\n', ''))

            self.counts.update({'genes': len(self.gene_names)})

    def create_proteome_index(self):
        self.fasta_file = self.optdatabase.get()
        
        saved_path = f'{self.home_idx}/{str.replace(self.fasta_file, ".fa", ".idx.csv")}'
        saved_path = str.replace(saved_path, '/fasta/', '/idxs/')

        if os.path.exists(saved_path):
            # Load corresponding index from file if it already exists
            self.proteome_index = pd.read_csv(saved_path)

        else:
        
            # Create proteome index de-novo

            self.proteome_index = pd.DataFrame(columns=['lineStart', 'lineEnd', 'header'])

            with open(f'static/fasta/{self.fasta_file}', 'r') as proteome:
                counter = 0
                for id, line in enumerate(proteome):
                    if ">" in line:
                        self.proteome_index.loc[counter, 'header'] = line
                        self.proteome_index.loc[counter, 'lineStart'] = id
                        
                        if counter !=0:
                            self.proteome_index.loc[counter-1, 'lineEnd'] = id-1


                        counter +=1

            self.proteome_index['gene'] = self.proteome_index['header'].str.extract('gene=(Smp_[0-9]{6})')
            self.proteome_index['transcript'] = self.proteome_index['header'].str.extract('transcript=(Smp_[0-9]{6}.[0-9])')
            self.proteome_index.to_csv(saved_path, index=False)

            

    def scrape_sequences(self):

        subset = self.proteome_index[self.proteome_index['gene'].isin(self.gene_names)].copy()

        self.counts.update({'transcripts':len(subset)})

        foList = []

        for idx, row in subset.iterrows():
            
            startLine = int(row.lineStart)
            endLine = int(row.lineEnd)

            pull = range(startLine, endLine+1, 1)

            with open(f'static/fasta/{self.fasta_file}', 'r') as proteome:
                
                for line, text in enumerate(proteome):
                    if line in pull:
                        foList.append(text)

        with open(self.output_file, 'w') as fileSublist:
            for obj in foList:
                fileSublist.write(obj)


fasta_scraper()