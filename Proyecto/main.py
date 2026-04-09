import os
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from scipy.signal import find_peaks
import json
print(os.getcwd())

def get_raman_spectrum(spectrum):
    if spectrum.ndim == 2:
    #Media de las intensidades en caso de que sea un array 2D
    #Se descartan los primeros y últimos 50 números
        y = np.median(spectrum[:, 50:2098], axis=0)
        return y
    else:
    #Extrae todas las intensidades, excluyendo los primeros y últimos 50 números
        y = spectrum[50:2098]
        return y

def find_molecules(molecules, all_shifts, peaks, intensities, filename, mtype):
    """
    función que busca correlaciones entre los shifts de los máximos y los shifts de las moléculas,
    solamente cuando todos los shifts de una molécula son encontradas se considera encontrado
    """
    #lista a devolver
    rows = []

    for molecule in molecules:

        #sacar los shifts de cada molécula
        molecule_shifts = molecules[molecule]
        #listas que se introducirán a molecules_detected
        shift_matches = []
        molecule_intensities = []
        shifts = []

        for shift in molecule_shifts:
            #lista de bools. True si el peak está a 5 cm^-1 de error
            mask = [abs(all_shifts[peak] - shift) <= 5
                    for peak in peaks]
            #lista con los índices en los que es True mask
            indexes = np.where(mask)[0]

            if len(indexes) > 0:
                #positivo para un shift
                shift_matches.append(True)
                #introducimos la medida del shift y la intensidad registrada
                for index in indexes:
                    shifts.append(all_shifts[peaks[index]])
                    molecule_intensities.append(intensities[peaks[index]])
            
            else:
                #introdimos un False si no ha coincidido con ningún máximo
                shift_matches.append(False)
                break

        if all(shift_matches):
            #si todos los shifts fueron detectados, se ha encontrado una cantidad de moléculas del tipo
            for i_val, s_val in zip(molecule_intensities, shifts):
                row = {
                    "file": filename,
                    "type": mtype,
                    "molecule": molecule,
                    "intensity": i_val,
                    "shift": s_val
                }
                rows.append(row)
    return rows

def plot_molecules(molecule_information, w):

    molecules, intensities, _ = molecule_information

    x = np.arange(len(molecules))

    for i, molecule_intensities in enumerate(intensities):
        n_shifts = len(molecule_intensities)

        for j, intensity in enumerate(molecule_intensities):
            offset = (j - (n_shifts-1)/2) * w
            plt.bar(x[i] + offset, intensity, w, align = 'center')

    plt.xticks(x, molecules)
    plt.show()

def get_jsons():
    with open(r"C:\Users\jiayu\OneDrive\Python\Proyecto\aminoacid_shifts.json", "r", encoding = "utf-8") as f:
        aminoacid_shifts = json.load(f)

    with open(r"C:\Users\jiayu\OneDrive\Python\Proyecto\carboxylic_acid_shifts.json", "r", encoding = "utf-8") as f:
        carboxylic_acid_shifts = json.load(f)

    with open(r"C:\Users\jiayu\OneDrive\Python\Proyecto\polycyclic_aromatic_shifts.json", "r", encoding = "utf-8") as f:
        polycyclic_aromatic_shifts = json.load(f)
    
    with open(r"C:\Users\jiayu\OneDrive\Python\Proyecto\nucleobase_shifts.json", "r", encoding = "utf-8") as f:
        nucleobase_shifts = json.load(f)
    
    return (aminoacid_shifts, carboxylic_acid_shifts, polycyclic_aromatic_shifts, nucleobase_shifts)
    
def analyze_file(molecule_shifts, input_file, contents, filename):

    aminoacid_shifts, carboxylic_acid_shifts, polycyclic_aromatic_shifts, nucleobase_shifts = molecule_shifts

    laser_nm = 248.6
    region_length = int((len(contents) - 9) / 3)

    wavelength_all = np.array([float(w) for w in contents[2].split(',')])
    wavelength = wavelength_all[50:2098] 

    #Solo usaremos el espectro de raman
    Region_1 = np.genfromtxt(input_file, skip_header = 5, max_rows = region_length, delimiter = ',') 
    spectrum = get_raman_spectrum(Region_1)

    raman_shifts = np.array([((1/laser_nm - 1/number) * 1e7) for number in wavelength])
    peaks, _ = find_peaks(spectrum, height = 30, prominence = 5)

    #todos los paquetes de información conformados por [nombres de molécula, intensidades registradas, shifts correspondientes]
    aminoacid_rows = find_molecules(aminoacid_shifts, raman_shifts, peaks, spectrum, filename, mtype = 'aminoacids')
    carboxylic_rows = find_molecules(carboxylic_acid_shifts, raman_shifts, peaks, spectrum, filename, mtype = 'carboxylic acids')
    polycyclic_rows = find_molecules(polycyclic_aromatic_shifts, raman_shifts, peaks, spectrum, filename, mtype = 'polycyclic aromatic hidrocarbons')
    nucleobase_rows = find_molecules(nucleobase_shifts, raman_shifts, peaks, spectrum, filename, mtype = 'nucleobases')

    return [aminoacid_rows, carboxylic_rows, polycyclic_rows, nucleobase_rows]
def main():

    #cambiar a archivo en donde se encuentran las muestras 
    folder = 'samples'
    all_rows = []
    molecule_shifts = get_jsons()

    for file in os.listdir(folder):
        if not file.endswith(".csv"):
            continue
    
        csv_path = os.path.join(folder, file)

        with open(csv_path, "r") as f:
            contents = f.readlines()

        molecule_rows = analyze_file(molecule_shifts, csv_path, contents, file)

        for sublist in molecule_rows:
            for row in sublist:
                all_rows.append(row) 
    
    df = pd.DataFrame(all_rows)

    #tiene shift_number, el indice del shift
    df["shift_index"] = df.groupby(["file", "type", "molecule"]).cumcount() + 1

    #df_shift solo tiene los shifts, y df_intensity solo intensidades
    df_shift = df.pivot(index=["file", "type", "molecule"], columns = "shift_index", values ="shift")
    print(df_shift)
    df_intensity = df.pivot(index=["file", "type", "molecule"], columns="shift_index", values="intensity")
    print(df_intensity)

    df_wide = pd.DataFrame(index = df_shift.index)

    #juntamos los dos 
    for i in df_shift.columns:
        df_wide[f"shift {i}"] = df_shift[i]
        df_wide[f"intensity {i}"] = df_intensity[i]

    df_wide.reset_index(inplace=True)
    print(df_wide)

    df_wide.to_excel("results.xlsx", index = False)
main()