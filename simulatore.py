import matplotlib.pyplot as plt
from costanti import PERIODIC_TABLE
from componenti import Collimator, Foil, Detector, run_simulation

# =========================================================================
# COSTANTI DI DEFAULT PER L'APPARATO SPERIMENTALE
# =========================================================================
E_DEF = 5.5                  # Energia cinetica di default [MeV]
COLL_DIST_DEF = 0.035          # Distanza collimatore di default [m]
COLL_RAD_DEF = 0.0005         # Raggio del foro del collimatore di default [m]
FOIL_POS_DEF = 0.05           # Posizione della lamina di default [m]
FOIL_MAT_DEF = "Au"          # Materiale della lamina di default (Oro)
DET_POS_DEF = 0.08            # Posizione dello schermo/rivelatore di default [m]
PIXEL_SIZE_DEF = 0.00005      # Dimensione del pixel dello schermo di default [m]
N_PARTICLES_DEF = 5000000     # Numero di particelle da simulare di default
WIDTH_DEF = 0.1            # Base e altezza rivelatore [m]
HEIGHT_DEF = 0.1

def richiedi_input_e_simula():
    """
    Gestisce l'interfaccia utente da terminale per configurare ed eseguire una simulazione.

    La funzione guida l'utente nell'inserimento dei parametri fisici e geometrici dell'esperimento.
    Assegna dei valori di default (costanti `_DEF`) qualora l'utente prema semplicemente INVIO.

    La funzione si occupa di:
    1. Parsing di stringhe per configurare lamine multiple (posizioni e materiali separati da spazi).
    2. Allineamento automatico tra array di posizioni e array di materiali se uno dei due è omesso.
    3. Lookup del numero atomico (Z) e del raggio atomico (in pm) all'interno del dizionario 
       `PERIODIC_TABLE` per i simboli inseriti.
    4. Conversione dinamica del raggio atomico da picometri a metri (moltiplicando per 1e-12) 
       da utilizzare come parametro R_max per il calcolo del parametro d'impatto b.
    5. Istanziazione automatica di tutti gli oggetti dell'apparato (`Collimator`, `Foil`, `Detector`) 
       e incapsulamento nel dizionario `setup`.
    6. Assegnazione di un'etichetta testuale personalizzata per identificare i set di dati nei grafici.

    Returns:
        tuple: Una tupla contenente i dati e la configurazione della simulazione eseguita:
            - etichetta (str): Nome identificativo del run inserito dall'utente o generato in automatico.
            - image (np.ndarray): Matrice 2D (heatmap) con i conteggi degli impatti sul rivelatore.
            - all_thetas (np.ndarray): Array 1D contenente gli angoli di deviazione finali complessivi [rad].
            - setup (dict): Il dizionario contenente gli oggetti dell'apparato geometrico configurato.
    """
    print("\n" + "-"*40)
    print(" NUOVA CONFIGURAZIONE SPERIMENTALE")
    print("-"*40)

    # 1. Energia
    inp = input(f"Scegliere l'energia cinetica della particella [MeV] (Default: {E_DEF}): ")
    energy = float(inp) if inp.strip() != "" else E_DEF

    # 2. Configurazione del foro di collimazione
    inp = input(f"Scegliere la distanza del foro di collimazione [m] (Default: {COLL_DIST_DEF}): ")
    collimator_distance = float(inp) if inp.strip() != "" else COLL_DIST_DEF
    
    inp = input(f"Scegliere il raggio del foro di collimazione [m] (Default: {COLL_RAD_DEF}): ")
    collimator_radius = float(inp) if inp.strip() != "" else COLL_RAD_DEF

    # 3. Configurazione Lamine
    print("\n[Configurazione Lamine]")
    print("Per lamine multiple: inserire i valori separati da spazio.")
    
    foil_pos_input = input(f"Scegliere la posizione/i delle lamine [m] (Default: {FOIL_POS_DEF}): ")
    foil_positions = [float(x) for x in foil_pos_input.split()] if foil_pos_input.strip() != "" else []
        
    foil_mat_input = input(f"Scegliere il simbolo chimico del materiale (Default: {FOIL_MAT_DEF}): ")
    input_symbols = [sym.strip().capitalize() for sym in foil_mat_input.split()] if foil_mat_input.strip() != "" else []

    if not foil_positions and not input_symbols:
        foil_positions = [FOIL_POS_DEF]
        input_symbols = [FOIL_MAT_DEF]
    elif len(foil_positions) == 0:
        foil_positions = [FOIL_POS_DEF] * len(input_symbols)
    elif len(input_symbols) == 0:
        input_symbols = [FOIL_MAT_DEF] * len(foil_positions)

    foil_zs = []
    foil_radii_m = [] 
    
    for sym in input_symbols:
        if sym in PERIODIC_TABLE:
            # (Nome, Z, raggio_pm)
            nome_elemento, z_valore, raggio_pm = PERIODIC_TABLE[sym]
            
            # Converte raggio da pm a metri (se non è None)
            if raggio_pm is not None:
                raggio_m = raggio_pm * 1e-12
                print(f" -> Elemento: {nome_elemento} ({sym}) | Z = {z_valore} | Raggio Atomico = {raggio_pm} pm")
            else:
                raggio_m = None
                print(f" -> Elemento: {nome_elemento} ({sym}) | Z = {z_valore} | Raggio non disponibile (Fallback: 100 pm)")
                
            foil_zs.append(z_valore)
            foil_radii_m.append(raggio_m)

    # 4. Configurazione del rivelatore
    print("\n[Configurazione Rivelatore]")
    inp = input(f"Scegliere la posizione dello schermo sensibile [m] (Default: {DET_POS_DEF}): ")
    detector_position = float(inp) if inp.strip() != "" else DET_POS_DEF
    
    inp = input(f"Scegliere la dimensione del pixel [m] (Default: {PIXEL_SIZE_DEF}): ")
    pixel_size = float(inp) if inp.strip() != "" else PIXEL_SIZE_DEF

    # 5. Numero di particelle
    inp = input(f"Scegliere le particelle da simulare (Default: {N_PARTICLES_DEF}): ")
    n_particles = int(inp) if inp.strip() != "" else N_PARTICLES_DEF  

    # Creazione oggetti dell'apparato inserendo  il raggio atomico convertito
    foils = [
        Foil(z_valore, pos, atomic_radius_m=raggio) 
        for z_valore, pos, raggio in zip(foil_zs, foil_positions, foil_radii_m)
    ]

    setup = {
        "energy_MeV": energy,
        "collimator": Collimator(distance=collimator_distance, radius=collimator_radius),
        "foils": foils,
        "detector": Detector(position_z=detector_position, width=WIDTH_DEF, height=HEIGHT_DEF, pixel_size=pixel_size)
    }

    print(f"\nEsecuzione della simulazione con {n_particles} particelle...")
    image, all_thetas = run_simulation(n_particles, setup)
    print("Simulazione completata")

    # nome per ogni set di dati
    etichetta = input("Inserisci un nome/etichetta per identificare questo grafico di dati: ")
    if etichetta.strip() == "":
        etichetta = f"E={energy}MeV, lamine={len(foil_positions)}"

    return etichetta, image, all_thetas, setup