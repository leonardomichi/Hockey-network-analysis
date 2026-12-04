# Hockey-network-analysis
Analisi degli assist tra compagni della mia squadra di hockey e relativa pubblicazione sui canali social in formato accessibile a un ampio pubblico.

## Contenuto
- `analisi reti.R`: costruzione del grafo orientato degli assist (arco da chi fa l'assist a chi segna, peso = numero di gol) e analisi di rete con `igraph`
- `analisi di rete hockey.pdf`: i risultati dell'analisi

## Dati
I dati vengono dai tabellini ufficiali FISR della stagione 2025/26 (22 partite) e non sono inclusi. I file CSV richiesti sono elencati all'inizio dello script, che va eseguito dalla cartella che li contiene.

## Licenza
Il codice R è rilasciato con licenza MIT (file `LICENSE`).
