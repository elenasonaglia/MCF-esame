import numpy as np
from costanti import E_CHARGE, EPS0, MEV_TO_J
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

class Source:
    """
    Rappresenta la sorgente radioattiva di particelle alfa utilizzata nella simulazione.

    Gestisce l'energia iniziale dei proiettili e genera geometricamente il fascio 
    sfruttando un campionamento angolare uniforme limitato dall'apertura del collimatore.
    """

    def __init__(self, energy_MeV):
        """
        Inizializza la sorgente impostando l'energia cinetica delle particelle.

        Args:
            energy_MeV (float): Energia cinetica iniziale delle particelle alfa in MeV.
        """
        self.energy = energy_MeV * MEV_TO_J
    
    def emit(self, n_particles, collimator_distance, collimator_radius):
        """
        Genera le posizioni iniziali e i vettori direzione delle particelle emesse.

        L'emissione simula una sorgente puntiforme posizionata nell'origine (0, 0, 0)
        che spara particelle in modo isotropo, ma campionando solo all'interno del cono
        geometrico delimitato dal foro del collimatore, per ottimizzare l'efficenza computazionale

        Args:
            n_particles (int): Numero totale di particelle alfa da generare.
            collimator_distance (float): Distanza lungo l'asse Z tra la sorgente e 
                                         il foro del collimatore [m].
            collimator_radius (float): Raggio del foro del collimatore [m].

        Returns:
            tuple: Una tupla contenente due array NumPy:
                - positions (np.ndarray): Matrice (N, 3) contenente le posizioni (x, y, z) 
                  iniziali delle particelle (tutte inizializzate a zero nell'origine).
                - directions (np.ndarray): Matrice (N, 3) di vettori tridimensionali unitari 
                  (dx, dy, dz) che indicano la direzione di volo iniziale di ciascuna particella.
        """
        positions = np.zeros((n_particles, 3))
        hypotenuse = np.sqrt(collimator_distance**2 + collimator_radius**2)
        cos_theta_max = collimator_distance / hypotenuse
        
        phi = 2 * np.pi * np.random.rand(n_particles)
        cos_theta = 1.0 - (1.0 - cos_theta_max) * np.random.rand(n_particles)
        sin_theta = np.sqrt(1.0 - cos_theta**2)
        
        directions = np.zeros((n_particles, 3))
        directions[:, 0] = sin_theta * np.cos(phi)
        directions[:, 1] = sin_theta * np.sin(phi)
        directions[:, 2] = cos_theta
        
        return positions, directions

class Collimator:
    """
    Rappresenta il collimatore nella simulazione.

    Ha il compito di intercettare il fascio di particelle e lasciar passare solo quelle
    che si trovano all'interno del raggio del foro all'altezza della coordinata Z stabilita.
    """

    def __init__(self, distance, radius):
        """
        Inizializza il collimatore impostando la sua posizione e l'apertura del foro.

        Args:
            distance (float): Posizione del collimatore lungo l'asse Z [m].
            radius (float): Raggio del foro di collimazione [m].
        """
        self.distance = distance
        self.radius = radius
    
    def filter(self, positions, directions):
        """
        Filtra le particelle calcolando la loro intersezione con il piano del collimatore.

        Utilizza un'intersezione retta-piano geometrica per proiettare la traiettoria di 
        ciascuna particella fino alla coordinata Z del collimatore. Successivamente applica 
        una maschera booleana circolare: le particelle che passano attraverso il foro vengono propagate con la 
        loro posizione aggiornata sulla superficie del collimatore.

        Args:
            positions (np.ndarray): Matrice (N, 3) delle posizioni attuali (x, y, z) delle particelle.
            directions (np.ndarray): Matrice (N, 3) dei vettori direzione (dx, dy, dz) delle particelle.

        Returns:
            tuple: Una tupla contenente due array NumPy filtrati:
                - new_positions (np.ndarray): Matrice (M, 3) con le nuove posizioni (x, y, z) 
                  delle sole M particelle sopravvissute, traslate sul piano Z del collimatore.
                - new_directions (np.ndarray): Matrice (M, 3) con i vettori direzione (dx, dy, dz) 
                  delle sole M particelle sopravvissute.
        """
        if len(positions) == 0:
            return positions, directions

        # Calcola il fattore di scala 't' per l'equazione parametrica della retta
        t = (self.distance - positions[:, 2]) / directions[:, 2]
        
        # Intersezione delle coordinate x e y sul piano Z del collimatore
        x_new = positions[:, 0] + directions[:, 0] * t
        y_new = positions[:, 1] + directions[:, 1] * t

        # Condizione geometrica del cerchio: x^2 + y^2 <= r^2
        mask = (x_new**2 + y_new**2) <= self.radius**2
        n_masked = np.sum(mask)
        
        # Crea le matrici per le particelle sopravvissute
        new_positions = np.zeros((n_masked, 3))
        new_positions[:, 0] = x_new[mask]
        new_positions[:, 1] = y_new[mask]
        new_positions[:, 2] = self.distance

        new_directions = directions[mask]
        return new_positions, new_directions
    




class Foil:
    """
    Rappresenta la lamina di materiale bersaglio nella simulazione.

    Gestisce l'interazione fisica tra le particelle alfa incidenti e i nuclei atomici
    della lamina tramite lo scattering coulombiano di Rutherford, calcolando analiticamente
    le nuove traiettorie tridimensionali dopo l'urto a partire dal raggio atomico specifico.
    """

    def __init__(self, z_value, position_z, atomic_radius_m=None):
        """
        Inizializza la lamina impostando il numero atomico, la posizione e il raggio di interazione.

        Args:
            z_value (int): Numero atomico (Z) del materiale della lamina.
            position_z (float): Posizione della lamina lungo l'asse Z [m].
            atomic_radius_m (float, optional): Raggio atomico massimo dell'elemento in metri, 
                utilizzato come limite superiore (R_max) per il campionamento dell'area efficace.
                Se impostato a None, viene applicato un valore di fallback di 1 Angstrom (1e-10 m).
        """
        self.Z = z_value  
        self.position_z = position_z
        # Se il raggio è None o non disponibile, usa un valore di fallback di 1 Angstrom (1e-10 m)
        self.R_max = atomic_radius_m if atomic_radius_m is not None else 1e-10
    
    def scatter(self, positions, directions, energy):
        """
        Simula il processo di scattering di Rutherford per il fascio di particelle attraverso la lamina.

        Il metodo esegue le seguenti fasi fisiche e geometriche:
        1. Filtra le particelle escludendo quelle che viaggiano in senso opposto o sono retrodiffuse (dz <= 0).
        2. Propaga linearmente le particelle superstiti fino alla coordinata Z della lamina.
        3. Campiona uniformemente sull'area d'interazione circolare (di raggio R_max) il parametro
           d'impatto 'b' (distanza minima teorica di approccio al singolo nucleo).
        4. Calcola l'angolo di deflessione polare 'theta' tramite la formula analitica di Rutherford 
           derivata dalla forza di Coulomb, e un angolo azimutale 'phi' casuale isotropo.
        5. Ruota il vettore direzione uscente nel sistema di riferimento globale del laboratorio 
           tramite matrici di trasformazione sferica se la particella incidente era fuori asse.

        Args:
            positions (np.ndarray): Matrice (N, 3) delle posizioni (x, y, z) pre-interazione [m].
            directions (np.ndarray): Matrice (N, 3) dei vettori direzione (dx, dy, dz) pre-interazione.
            energy (float): Energia cinetica delle particelle incidenti in Joule.

        Returns:
            tuple: Una tupla contenente i risultati dello scattering per la lamina corrente:
                - new_positions (np.ndarray): Matrice (M, 3) delle posizioni aggiornate sulla superficie della lamina.
                - new_dirs (np.ndarray): Matrice (M, 3) dei nuovi vettori direzione normalizzati dopo l'urto.
                - theta (np.ndarray): Array (M,) contenente gli angoli di scattering polari locali [rad] 
                  generati esclusivamente dall'interazione con questa lamina.
        """
        n = len(positions)
        if n == 0:   
            return positions, directions, np.array([])
        
        # 1. Filtro direzione concorde all'asse Z
        mask = directions[:, 2] > 0
        positions = positions[mask]
        directions = directions[mask]
        new_positions = positions.copy()
        
        # 2. Propagazione geometrica sul piano della lamina
        z_shift = self.position_z - new_positions[:, 2]
        t_foil = z_shift / directions[:, 2] 
        new_positions[:, 0] = new_positions[:, 0] + directions[:, 0] * t_foil
        new_positions[:, 1] = new_positions[:, 1] + directions[:, 1] * t_foil
        new_positions[:, 2] = self.position_z
        
        # 3. Generazione del parametro d'impatto b usando self.R_max 
        u = np.random.rand(len(new_positions)) 
        b = self.R_max * np.sqrt(u) 
        b[b == 0] = 1e-25  # Evita la divisione per zero nel calcolo di theta
        
        # 4. Calcolo analitico dell'angolo di scattering (Formula di Rutherford)
        factor = (2 * self.Z * (E_CHARGE**2)) / (4 * np.pi * EPS0 * energy)
        theta = 2 * np.arctan(factor / b) 
        phi = 2 * np.pi * np.random.rand(len(new_positions))
        
        # Coordinate locali del vettore scatterato rispetto alla direzione incidente
        dx_loc = np.sin(theta) * np.cos(phi)
        dy_loc = np.sin(theta) * np.sin(phi)
        dz_loc = np.cos(theta)

        # 5. Rotazione e cambio di sistema di riferimento (Locale -> Laboratorio)
        norm_xy = np.sqrt(directions[:, 0]**2 + directions[:, 1]**2)
        on_axis = (norm_xy == 0)
        off_axis = (norm_xy != 0)
        
        new_dirs = np.zeros_like(directions)

        # Caso semplice: particella parallela all'asse Z
        if np.any(on_axis): 
            new_dirs[on_axis, 0] = dx_loc[on_axis]
            new_dirs[on_axis, 1] = dy_loc[on_axis]
            new_dirs[on_axis, 2] = dz_loc[on_axis]

        # Caso generale: rotazione 3D per vettori inclinati rispetto all'asse Z
        if np.any(off_axis):
            new_dirs[off_axis, 0] = (
                (directions[off_axis, 0] * directions[off_axis, 2] / norm_xy[off_axis]) * dx_loc[off_axis]
                - (directions[off_axis, 1] / norm_xy[off_axis]) * dy_loc[off_axis]
                + directions[off_axis, 0] * dz_loc[off_axis]
            )
            new_dirs[off_axis, 1] = (
                (directions[off_axis, 1] * directions[off_axis, 2] / norm_xy[off_axis]) * dx_loc[off_axis]
                + (directions[off_axis, 0] / norm_xy[off_axis]) * dy_loc[off_axis]
                + directions[off_axis, 1] * dz_loc[off_axis]
            )
            new_dirs[off_axis, 2] = (
                -norm_xy[off_axis] * dx_loc[off_axis]
                + directions[off_axis, 2] * dz_loc[off_axis]
            )

        # Normalizzazione finale dei vettori direzione
        norm = np.sqrt(new_dirs[:, 0]**2 + new_dirs[:, 1]**2 + new_dirs[:, 2]**2) + 1e-25
        new_dirs /= norm[:, np.newaxis]
        
        return new_positions, new_dirs, theta


class Detector:
    """
    Rappresenta lo schermo rivelatore sensibile alla posizione .

    Discretizza un'area bidimensionale piana in una griglia regolare di pixel e registra
    il numero di impatti per ciascun elemento della griglia tramite istogrammi 2D, generando
    un'immagine digitale (heatmap) delle particelle intercettate.
    """

    def __init__(self, position_z, width, height, pixel_size):
        """
        Inizializza il rivelatore, calcola la risoluzione della griglia e configura la matrice dell'immagine.

        Args:
            position_z (float): Posizione dello schermo lungo l'asse Z [m].
            width (float): Larghezza totale dello schermo lungo l'asse X [m].
            height (float): Altezza totale dello schermo lungo l'asse Y [m].
            pixel_size (float): Dimensione lineare del singolo pixel quadrato [m].
        """
        self.position_z = position_z
        self.width = width        
        self.height = height      
        self.pixel_size = pixel_size  
        
        # Calcolo del numero di pixel (risoluzione della matrice)
        self.nx = int(self.width / self.pixel_size)
        self.ny = int(self.height / self.pixel_size)
        
        # Matrice dei conteggi (inizializzata a zero)
        self.image = np.zeros((self.ny, self.nx), dtype=int)
    
    def detect(self, positions, directions):
        """
        Registra la posizione d'impatto delle particelle sullo schermo e aggiorna la matrice dei conteggi.

        Il metodo esegue le seguenti operazioni :
        1. Propaga linearmente le particelle dall'ultima posizione nota fino al piano Z del rivelatore.
        2. Definisce i vettori dei bordi dei pixel (*edges*) centrando lo schermo rispetto all'origine (0,0).
        3. Esegue un istogramma bidimensionale delle coordinate di impatto (x, y) per ripartire le particelle
           nei rispettivi pixel.
        4. Traspone la matrice risultante per far coincidere l'asse X con le colonne e l'asse Y con le righe,
           sommando i nuovi conteggi all'immagine cumulativa della simulazione corrente.

        Args:
            positions (np.ndarray): Matrice (N, 3) delle posizioni (x, y, z) pre-rivelazione.
            directions (np.ndarray): Matrice (N, 3) dei vettori direzione (dx, dy, dz) delle particelle.

        Returns:
            np.ndarray: Matrice NumPy bidimensionale (ny, nx) contenente l'immagine aggiornata dei 
            conteggi cumulativi per pixel.
        """
        if len(positions) == 0:
            return self.image
        
        # 1. Proiezione lineare delle traiettorie sul piano Z del rivelatore
        z_shift = self.position_z - positions[:, 2]
        t_det = z_shift / directions[:, 2]
        x_det = positions[:, 0] + directions[:, 0] * t_det
        y_det = positions[:, 1] + directions[:, 1] * t_det
        
        # 2. Definizione dei confini spaziali dei bin (pixel)
        x_edges = np.linspace(-self.width / 2, self.width / 2, self.nx + 1)
        y_edges = np.linspace(-self.height / 2, self.height / 2, self.ny + 1)
        
        # 3. Binning spaziale e accumulo dei dati nell'immagine
    
        # La trasposta (.T) è necessaria perché np.histogram2d mappa l'asse X sulle righe 
        # e l'asse Y sulle colonne, mentre la visualizzazione standard di plt.imshow() 
        # richiede l'asse Y sulle righe (verticale) e l'asse X sulle colonne (orizzontale).
        counts, _, _ = np.histogram2d(x_det, y_det, bins=(x_edges, y_edges))  #_,_ sarebbero gli array dei bordi dei bin lungo l'asse X e Y
        self.image += counts.T.astype(int)
        
        return self.image

def run_simulation(n_particles, setup):
    """
    Esegue il ciclo completo della simulazione dello scattering di Rutherford, collezionando i dati dell'esperimento.

    Args:
        n_particles (int): Numero totale di particelle alfa da generare inizialmente.
        setup (dict): Dizionario di configurazione contenente gli oggetti.

    Returns:
        tuple: Una tupla contenente i risultati aggregati della simulazione:
            - image (np.ndarray): Matrice 2D (heatmap) con i conteggi degli impatti sui pixel.
            - final_thetas (np.ndarray): Array 1D contenente gli angoli di deviazione finali 
              delle particelle rispetto all'asse Z [rad] all'uscita del sistema.
    """
    src = Source(setup["energy_MeV"])
    collimator = setup["collimator"]
    
    positions, directions = src.emit(n_particles, collimator.distance, collimator.radius)
    positions, directions = collimator.filter(positions, directions)
    
    all_thetas = []
    for foil in setup["foils"]:
        positions, directions, theta = foil.scatter(positions, directions, src.energy)
        if len(theta) > 0:
            all_thetas.append(theta)

    final_thetas = np.arccos(np.clip(directions[:, 2], -1.0, 1.0))
    
    image = setup["detector"].detect(positions, directions)
    
    return image,final_thetas 



def plot_results(image, all_thetas, setup):
    """
    Genera e mostra i grafici analitici dei risultati della simulazione.

    La funzione produce tre visualizzazioni distinte distribuite su due finestre:
    1. Una prima figura contenente due mappe di calore (heatmap) 2D affiancate:
        - A sinistra: La vista completa del rivelatore (espressa in millimetri e centrata 
          nell'origine) per osservare la dispersione totale delle particelle.
        - A destra: Un ingrandimento millimetrico (zoom) focalizzato sulla macchia centrale 
          per analizzare la struttura geometrica fine del fascio collimato.
    2. Una seconda figura contenente un grafico a dispersione con linea di tendenza (in scala 
       logaritmica sull'asse Y) che mostra l'andamento del conteggio delle particelle in 
       funzione dell'angolo theta in gradi, escludendo i bin vuoti.

    Args:
        image (np.ndarray): Matrice 2D contenente i conteggi cumulativi dei pixel del rivelatore.
        all_thetas (np.ndarray): Array 1D con gli angoli di scattering finali registrati [rad].
        setup (dict): Dizionario di configurazione geometrica.

    Returns:
        tuple: Una tupla (lim_min, lim_max) che indica i limiti in millimetri applicati 
               allo zoom dinamico della macchia centrale. Restituisce (None, None) se vuoto.
    """
    # --- GRAFICO 1 & 2: Heatmap Completa e Zoom Affiancato 
    # DEFINIZIONE DELLA CMAP GLOBALE CON SFONDO NERO PER CONTEGGI PARI A 0
    CMAP_CUSTOM = plt.cm.inferno.copy() 
    CMAP_CUSTOM.set_under("black")
    CMAP_CUSTOM.set_bad("black")
    fig, (ax1, ax_zoom) = plt.subplots(1, 2, figsize=(12, 5))
    
    w_mm = setup["detector"].width * 1000  # da m a mm
    h_mm = setup["detector"].height * 1000
    extent = [-w_mm / 2, w_mm / 2, -h_mm / 2, h_mm / 2]

    # Vista totale
    im1 = ax1.imshow(image, cmap=CMAP_CUSTOM, origin="lower", extent=extent,
                     norm=LogNorm(vmin=1))
    fig.colorbar(im1, ax=ax1, label="Conteggi per pixel")
    ax1.set_xlabel("x [mm]")
    ax1.set_ylabel("y [mm]")
    ax1.set_title("Rivelatore completo ")

    # Zoom sulla macchia centrale
    pixel_size_mm = setup["detector"].pixel_size * 1000
    coordinate_y, coordinate_x = np.where(image > 0)
    
    if len(coordinate_x) > 0:
        nx, ny = image.shape
        pos_x_mm = (coordinate_x - nx / 2) * pixel_size_mm
        pos_y_mm = (coordinate_y - ny / 2) * pixel_size_mm
        
     
        zoom = max(2 * max(np.std(pos_x_mm), np.std(pos_y_mm)), 1.5)
        lim_min, lim_max = -zoom, zoom
    
    # 3. Pannello zoommato sul secondo asse
    im_zoom = ax_zoom.imshow(image, cmap=CMAP_CUSTOM, origin="lower", extent=extent, 
                             norm=LogNorm(vmin=1))
    fig.colorbar(im_zoom, ax=ax_zoom, label="Conteggi per pixel")
    ax_zoom.set_xlabel("x [mm]")
    ax_zoom.set_ylabel("y [mm]")
    ax_zoom.set_title("Zoom sulla macchia")
    
    # Applica lo zoom se calcolato
    if 'lim_min' in locals():
        ax_zoom.set_xlim(lim_min, lim_max)
        ax_zoom.set_ylim(lim_min, lim_max)
        
    fig.tight_layout()
    plt.show()
    
    # --- GRAFICO 3: Numero di particelle in funzione di theta ---
    plt.figure(figsize=(8, 5.5))
    thetas_deg = np.degrees(all_thetas)
    theta_medio = np.mean(thetas_deg) if len(thetas_deg) > 0 else 0
    counts, bins = np.histogram(thetas_deg, bins=180, range=(0, 90))
    bin_centers = (bins[:-1] + bins[1:]) / 2
    valid = counts > 0

    plt.plot(bin_centers[valid], counts[valid], color="purple", linestyle="-", linewidth=2, zorder=2)
    plt.scatter(bin_centers[valid], counts[valid], color="purple", s=30, edgecolor="navy", zorder=3, 
                label=rf"Dati Simulati MC ($\langle\theta\rangle$ = {theta_medio:.2f}°)")
    
    plt.title(" Numero di particelle vs angolo di scattering")
    plt.xlabel("angolo di scattering $\\theta$ [gradi] ")
    plt.ylabel("numero di particelle rilevate")
    plt.yscale("log")
    plt.xlim(0, 90)
    plt.grid(True, which="both", linestyle="-", color="lightgray", alpha=0.7)
    plt.legend()
    plt.tight_layout()
    plt.show()
    return locals().get('lim_min', None), locals().get('lim_max', None)