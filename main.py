
import matplotlib.pyplot as plt
import numpy as np
from simulatore import richiedi_input_e_simula
from componenti import plot_results
from matplotlib.colors import LogNorm


def main():
    """
    Gestisce un ciclo interattivo che permette di eseguire fino a un massimo di 4 simulazioni in sequenza. 

    Funzionamento:
    1. Per ogni iterazione viene invocata `richiedi_input_e_simula()`. 
       I dati restituiti vengono salvati nel dizionario `storico_simulazioni`.
    2. Al termine del ciclo, se è stata eseguita una sola simulazione, il programma 
       termina senza mostrare confronti (in quanto già visualizzati singolarmente).
    3. Se sono state eseguite più simulazioni, viene generata una galleria di confronto 
       dei rivelatori, il numero di simulazioni determina come vengono disposte:
       - 2 simulazioni: disposte affiancate su una singola riga (1x2).
       - 3 o 4 simulazioni: disposte su una griglia quadrata (2x2)
    4. Genera un grafico di confronto finale sovrapponendo gli istogrammi dei conteggi
       delle particelle in funzione degli angoli di scattering (in scala logaritmica sull'asse Y).
    """
    print("=" * 50)
    print("   SIMULAZIONE SCATTERING RUTHERFORD MULTI-RUN   ")
    print("=" * 50)

    storico_simulazioni = {}
    ancora = True
    contatore = 1
    MAX_RUNS = 4

    while ancora and contatore <= MAX_RUNS:
        print(f"\n--- CONFIGURAZIONE SIMULAZIONE #{contatore} ---")
        
        risultato = richiedi_input_e_simula()
        
        if risultato is not None:
            etichetta, image, all_thetas, setup = risultato
            
            # Mostra i grafici individuali e raccoglie i limiti dello zoom centrale
            lim_min, lim_max = plot_results(image, all_thetas, setup)
            
            storico_simulazioni[etichetta] = (image, all_thetas, setup, lim_min, lim_max)
            contatore += 1
            
        # Se abbiamo raggiunto il limite massimo, interrompiamo il ciclo
        if contatore > MAX_RUNS:
            print(f"\n[Info] Raggiunto il limite massimo consentito di {MAX_RUNS} simulazioni.")
            ancora = False
        else:
            scelta = input("\nVuoi eseguire un'altra simulazione da confrontare con questa? (s/n): ")
            if scelta.strip() != 's':
                ancora = False

    n_simulazioni = len(storico_simulazioni)

    if n_simulazioni == 0:
        print("\nNessun dato raccolto. Uscita.")
        return
        
    if n_simulazioni == 1:
        print("\nHai eseguito una sola simulazione. Non ci sono altri set di dati con cui fare un confronto.")
        print("Programma terminato correttamente.")
        return

    # --- FASE DI CONFRONTO (Eseguita solo se n_simulazioni >= 2) ---

    print(f"\nGenerazione della galleria di confronto dei rivelatori ({n_simulazioni} run rilevati)...")
    
    if n_simulazioni == 2:
        fig_immagini, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.5))
        lista_assi = [ax1, ax2]
    else:
        fig_immagini, (riga1, riga2) = plt.subplots(2, 2, figsize=(10, 8))
        ax1, ax2 = riga1
        ax3, ax4 = riga2
        lista_assi = [ax1, ax2, ax3, ax4]
        
    # DEFINIZIONE DELLA CMAP GLOBALE CON SFONDO NERO PER CONTEGGI PARI A 0
    CMAP_CUSTOM = plt.cm.inferno.copy()
    CMAP_CUSTOM.set_under("black")
    CMAP_CUSTOM.set_bad("black")
    

    fig_immagini.suptitle("Confronto rivelatori", fontsize=16, fontweight='bold')   
    
    for i, ax in enumerate(lista_assi):
        if i < n_simulazioni:
            etichetta = list(storico_simulazioni.keys())[i]
            
            image, _, setup, lim_min, lim_max = storico_simulazioni[etichetta]
            
            w_mm = setup["detector"].width * 1000
            h_mm = setup["detector"].height * 1000
            
            vmax_val = max(image.max(), 2) # Per evitare problemi di scala se vuoto
            
            im = ax.imshow(
                image,
                cmap=CMAP_CUSTOM,
                origin="lower",
                extent=[-w_mm / 2, w_mm / 2, -h_mm / 2, h_mm / 2],
                norm=LogNorm(vmin=1, vmax=vmax_val)
            )
            fig_immagini.colorbar(im, ax=ax, label="Conteggi per pixel")
            ax.set_xlabel("x [mm]")
            ax.set_ylabel("y [mm]")
            
            if lim_min is not None and lim_max is not None:
                ax.set_xlim(lim_min, lim_max)
                ax.set_ylim(lim_min, lim_max)
                ax.set_title(f"Rivelatore: {etichetta} (zoom)")
            else:
                ax.set_title(f"Rivelatore: {etichetta} (vista completa)")
            
        else:
            ax.axis('off')
    
    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.show()


    
# 2. CONTEGGI DEGLI ANGOLI DI SCATTERING (Confronto finale con Zoom a 15°)
    print("Generazione dei grafici di confronto angolare finale...")
    
    fig_angoli, (ax_completo, ax_zoom) = plt.subplots(1, 2, figsize=(15, 6))
    
    for etichetta, dati in storico_simulazioni.items():
        image, thetas, setup, _, _ = dati  
        thetas_deg = np.degrees(thetas)
        
        theta_medio = np.mean(thetas_deg) if len(thetas_deg) > 0 else 0
        etichetta_legenda = rf"{etichetta} ($\langle\theta\rangle$ = {theta_medio:.2f}°)"
        
        # Grafico completo (0-90 gradi)
        ax_completo.hist(
            thetas_deg, bins=180, range=(0, 90), histtype='step', 
            linewidth=2, label=etichetta_legenda, density=False, alpha=0.6
        )
        
        # Grafico zoomato (0-15 gradi)
        ax_zoom.hist(
            thetas_deg, bins=30, range=(0, 15), histtype='step', 
            linewidth=2, label=etichetta_legenda, density=False, alpha=0.6
        )
                
   # --- Configurazione Grafico 1: Completo ---
    ax_completo.set_title("Distribuzione Completa")
    ax_completo.set_xlabel(r"Angolo di scattering $\theta$ [gradi]") 
    ax_completo.set_ylabel("Conteggi")  
    ax_completo.set_yscale("log")
    ax_completo.set_xlim(0, 90)
    ax_completo.grid(True, which="both", linestyle="--", alpha=0.5)

    # --- Configurazione Grafico 2: Zoom 0-15° ---
    ax_zoom.set_title(r"Zoom primi $15^\circ$ (Scattering Multiplo)")
    ax_zoom.set_xlabel(r"Angolo di scattering $\theta$ [gradi]") 
    ax_zoom.set_ylabel("Conteggi")  
    ax_zoom.set_yscale("log")
    ax_zoom.set_xlim(0, 15)
    ax_zoom.grid(True, which="both", linestyle="--", alpha=0.5)

    # --- AGGIUNTA DEL RIQUADRO (INSET)  IN ALTO A DESTRA ---
    ax_inset = ax_zoom.inset_axes([0.55, 0.5, 0.4, 0.4])
    
    for etichetta, dati in storico_simulazioni.items():
        image, thetas, setup, _, _ = dati  
        thetas_deg = np.degrees(thetas)
        ax_inset.hist(thetas_deg, bins=50, range=(0, 1), histtype='step', linewidth=1.5, alpha=0.8)
        
    ax_inset.set_xlim(0, 0.8)          
    ax_inset.set_yscale("log")         
    ax_inset.grid(True, linestyle=":", alpha=0.5)
    ax_inset.tick_params(axis='both', which='major', labelsize=8)
    ax_inset.set_title("Dettaglio picco ", fontsize=9)
    
    for spine in ax_inset.spines.values():
        spine.set_visible(False)

    fig_angoli.suptitle("Confronto distribuzioni angolari dello scattering", fontsize=14, fontweight='bold')

    handles, labels = ax_completo.get_legend_handles_labels()

    fig_angoli.legend(handles, labels, loc='lower center', bbox_to_anchor=(0.5, 0.02), 
                      ncol=2, fontsize=10, frameon=True)
    

    plt.tight_layout(rect=[0, 0.12, 1, 0.92])
    plt.show()
    
    print("\nProgramma terminato correttamente")


if __name__ == "__main__":
    main()  