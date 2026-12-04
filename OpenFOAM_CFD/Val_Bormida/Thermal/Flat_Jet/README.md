# Getto caldo e trasporto di gas diluito su terreno piano

**Simone Testino · GeoFAIR × Val Bormida**
Banco numerico indipendente, costruito con OpenCFD OpenFOAM v2512. Il banco isola l’effetto del vento trasversale e della spinta termica in condizioni note. Il tracciante rappresenta la diluizione di un gas in quantità sufficientemente piccola da lasciare invariata la densità della miscela. La concentrazione alla bocca, C₀, è il riferimento. Un valore 0,1 indica un decimo di C₀. Il confronto non assegna al marcatore una specie chimica, una concentrazione ambientale o una tossicità.

## Lettura dei campi

Aprire **Banco_gas_vento.blend** accanto alla cartella **gas-vdb**. Le otto scene in alto a destra si distinguono per vento, temperatura imposta alla bocca e grandezza osservata: Gas o Heat. Premere la barra spaziatrice per muoversi tra dieci campi effettivamente scritti a intervalli di 3 secondi. Il colore del gas segue C/C₀; il colore del calore segue (T − 300 K)/12 K. L’opacità aiuta a leggere il volume. Nel manuale HTML le sezioni permettono di leggere il valore numerico. I volumi sono ricavati dalle celle native a 0,15 m; la versione web usa medie su blocchi di otto celle, a passo 0,30 m. Le tre istantanee web si riferiscono a 6, 15 e 30 s. La direzione selezionabile sul banco ruota insieme il dominio, il vento e la vista in pianta. Gli scenari di vento su terreno reale hanno condizioni al contorno e soluzioni distinte.

| Vento trasversale (m/s) | Temperatura alla bocca (K) | Ambiente (K) | C/C₀ alla bocca |
|---:|---:|---:|---:|
| 0,4 | 312 | 300 | 1 |
| 0,7 | 312 | 300 | 1 |
| 1,2 | 312 | 300 | 1 |
| 0,7 | 300 | 300 | 1 |

La bocca misura 0,60 × 0,60 m, a 1,80 m dal piano. L’aria esce verticalmente a 1,50 m/s e la portata volumetrica effettiva è 0,54 m³/s. Si tratta di quattro casi illustrativi di laboratorio numerico. Con pressione di riferimento di 101325 Pa e costante specifica 287,05 J/(kg K), la densità ideale secca alla bocca è 1,13 kg/m³ a 312 K e 1,18 kg/m³ a 300 K. Sono valori diagnostici; il solver evolve la velocità con l’approssimazione di Boussinesq, β = 1/300 K⁻¹ e βΔT ≤ 0,04.

## Metodo e limiti

Il parallelepipedo è lungo 18 m, largo 6 m e alto 6 m. L’origine x è all’ingresso del vento; la bocca è centrata a x = 5,1 m, y = 0. Le pareti di suolo e condotto impongono aderenza, i lati e il tetto consentono scorrimento. Il trasporto è transitorio, con turbolenza RANS k–ε, intensità d’ingresso del 5%, viscosità cinematica 1,5 × 10⁻⁵ m²/s e convezione upwind. Il flusso di tracciante è risolto a ogni passo sulla portata corretta dalla pressione. La diffusività è ν/Sc + νₜ/Scₜ, con Sc = 1 e Scₜ = 0,7. L’energia usa Pr = 0,71 e Prₜ = 0,85. I coefficienti rappresentano assunzioni esplicite; reazioni, deposizione, galleggiamento composizionale e meteorologia reale richiedono modelli ulteriori. [OpenCFD, trasporto di scalari](https://www.openfoam.com/documentation/guides/latest/doc/guide-fos-solvers-scalar-transport.html)

Il controllo isotermo conserva 300 K in tutte le celle per 30 s e sviluppa comunque un campo di C/C₀. Nel secondo esperimento di controllo, il getto entra a 312 K in entrambi i casi e si cambia solo β. A x = 10,5 m, quindi 5,4 m a valle della bocca, il baricentro dell’eccesso di temperatura sull’intera sezione a t = 30 s è a quota 4,226 m con galleggiamento e 3,531 m con β = 0. Il baricentro è una media pesata e non identifica il bordo del getto. Ogni esecuzione fine usa 191808 celle, con quattro celle per lato della bocca.

La quota dipende anche dalle condizioni al contorno. Nella verifica a passo 0,30 m, raddoppiando l’altezza del tetto a 12 m il baricentro a x = 10,5 m passa da 4,447 a 4,537 m. A x = 16,5 m passa da 4,857 a 6,019 m. La parte terminale risente sensibilmente del tetto. Il modello non giustifica il trasferimento di queste quote a un camino industriale. Il primo tentativo non conservava la temperatura ambiente durante l’inizializzazione ed è stato escluso. Il generatore attuale usa convezione scalare bounded durante la correzione iniziale della continuità.

## Riproduzione

Richiesti OpenCFD OpenFOAM v2512, Python 3 con NumPy, i binding Python OpenVDB di Blender, e Matplotlib/FFmpeg per le figure. Dalla cartella di questo file impostare FOAM_BASHRC al percorso etc/bashrc dell’installazione. Ogni comando di calcolo richiede una nuova destinazione.

    mkdir -p cases gas-cases
    ./run.sh cases/coarse-active 0.30 active
    ./run.sh cases/fine-active 0.15 active
    ./run.sh cases/fine-passive 0.15 passive
    ./run.sh cases/coarse-tall 0.30 active 12
    ./run.sh gas-cases/W04-T312 0.15 active 6 --wind 0.4 --source-k 312 --tracer
    ./run.sh gas-cases/W07-T312 0.15 active 6 --wind 0.7 --source-k 312 --tracer
    ./run.sh gas-cases/W12-T312 0.15 active 6 --wind 1.2 --source-k 312 --tracer
    ./run.sh gas-cases/W07-T300 0.15 active 6 --wind 0.7 --source-k 300 --tracer
    python3 export.py
    python3 explorer.py
    python3 gas_volume.py
    blender --background --python build_blender.py -- --gas --preview
    python3 figures.py --video

I controlli nei file checks.json e assets/audit.json riguardano mesh, completamento fino a 30 s, temperatura, tracciante, residuo di portata sulle sette superfici, picco del numero di Courant e scrittura dei campi. Ogni volume OpenVDB viene riletto e confrontato con le celle native. La verifica di ripetibilità dei due casi fini termici ha confrontato byte per byte T, U e φ a tutti i dieci istanti. La tabella pubblica arrotonda a 254 intervalli per campo. I controlli interni conservano la precisione del solver.

La verifica aggiuntiva in assets/scalar-budget.json ricostruisce il volume di marcatore nel banco e ne integra il flusso convettivo in uscita, con regola dei trapezi ogni 3 s. Nei quattro casi, stock più uscita supera l’ingresso convettivo dello 0,08–0,13%. La diffusione sulle superfici a valore imposto e la quadratura temporale limitano questa stima.

L’animazione del banco e i confronti numerici indicano il comportamento entro queste condizioni. Per una valutazione locale occorrono geometria e dati fisici del camino, meteorologia verticale pertinente e un confronto tridimensionale con misure indipendenti.
