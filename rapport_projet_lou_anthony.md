# Transmission multi-porteuse CSS (Chirp Spread Spectrum)
 
**Polytech Montpellier, Département E.I.I., Formation S.E. 5ème année, 2026/27**
**Module : Électronique pour les communications numériques**
 
- **Binôme :** Vacher Lou / Fleury Anthony
- **Encadrant :** Vena Arnaud / Vayssade Thibault
- **Date de rendu :** 15 Décembre 2026
 
---
 
## Sommaire
 
1. Introduction
2. Partie I : Simulation sous Python
3. Partie II : Implémentation sur radio logicielle
4. Conclusion
5. Annexes
 
---
 
## 1. Introduction
 
- Contexte : modulation par étalement de spectre chirp (CSS), utilisée notamment par LoRa.
- Objectif du projet : simuler puis implémenter une chaîne de transmission CSS multi-porteuse transmettant une image `.bmp` noir et blanc.

### 1.1 Rappel du cahier des charges
 
| Paramètre | Valeur |
|---|---|
| Fréquence d'échantillonnage `fe` | 1 MHz |
| Bande passante d'un chirp `BW` | 20 kHz |
| Facteur d'étalement `SF` | 7 (M = 2^SF = 128 chips/symbole) |
| Durée d'un symbole `Tsymb = 2^SF / BW` | 6,4 ms |
| Fréquence symbole `fsymb` | ≈ 156,25 symboles/s par sous-porteuse |
| Nombre de sous-porteuses | 4 |
| Fréquences centrales | f0 = 15 kHz, f1 = 40 kHz, f2 = 65 kHz, f3 = 90 kHz |
| Bandes occupées | [5;25], [30;50], [55;75], [80;100] kHz |
| Débit binaire brut | 4 × 7 × 156,25 ≈ 4,4 kbit/s |
 
![schémas_de_principe](pictures/schema_de_principe.png)
 
---
 
## 2. Partie I : Simulation sous Python
 
### 2.1 Émetteur
 
#### 2.1.1 Source : image `.bmp` et flot binaire série

Nous avons trois image `.bmp` de différente taille. Les images sont codé sous la forme 1 bit = 1 pixel. La plus petite image fait une taille de 41x41 pixels et 390 Bytes soit 3120 bits. La plus grande fait 413x413 pixels et 21,5 kB soit 172 000 bits.
 **Figure 1 :** image 413x413 pixels.
![image.bmp](imageL.bmp)

#### 2.1.2 Logique S/P et codage 7 bits → symbole

L'objectif ici est de mettre en place un codage de 7 bits envoyé sur 4 modulatateur CSS. Pour cela nous avons transformé notre fichier binaire en paquet de 28 bits.

Etant donné que le nombre de bits du fichier n'est pas un multiple de 28 nous avons donc fait un bourrage de 0 sur le dernier paquet. Ces zéros sont retiré à la reception

Par la suite on code chaque symbole en entier de 0 à 127 (MSB en premier)

- Vérification du codage/décodage sans canal : erreurs binaires = ... 

**Figure 2 :** image émise vs image reçue.
![image.bmp](imageM.bmp) ![image.bmp](imageR.bmp)
 
#### 2.1.3 Chirp de base
- Expression du chirp de base en bande de base : balayage linéaire de −BW/2 à +BW/2, pente `BW/T`.
- Phase : φ(t) = 2π(−BW/2 · t + (BW/2T) · t²).
- **Figure 3 :** début et fin du chirp (I et Q), vérification des fréquences instantanées.

![debut_fin_chirp](pictures/chirp_start_end.png) 
 
- **Figure 4 :** spectre (FFT) du chirp de base.

![fft_chirp](pictures/spectre_chirp_base.png) 
- **Figure 5 :** spectrogramme du chirp de base.

![chirp de base](pictures/chirp_de_base.png) 
 
#### 2.1.4 Modulateur CSS (décalage circulaire)
- Principe : décalage circulaire de `s × (N/M)` échantillons (`sps = 50` échantillons par chip).
- Transposition sur la sous-porteuse fk.
- **Figure 6 :** signaux temporels pour différents symboles (s = 0, 32, 64, 127).

![signaux temp](pictures/signaux_temp.png) 

- **Figure 7 :** spectrogramme d'une sous-porteuse (visualisation du décalage circulaire).

![decalage chirp ](pictures/decalage_chirp.png) 

 
#### 2.1.5 Multiplexage fréquentiel (somme des 4 voies)
- Somme des 4 sous-porteuses.
- **Figure 8 :** spectre du signal multi-porteuse (4 bandes attendues).

![fft_chirp](pictures/fft_chirp.png) 

- **Figure 9 :** spectrogramme du signal multi-porteuse.

 ![spect_chirp_](pictures/spectr_chirp.png) 
- Commentaires : bandes occupées, recouvrement éventuel, puissance totale.
 
### 2.2 Canal de transmission
- Modèle : fil + bruit blanc gaussien additif (AWGN) complexe.
- Définition du SNR (ici dans la bande de 20 kHz) et lien avec la puissance de bruit sur la bande fe :
  σ² = (Ps / SNR) · fe / BW.
- **Figure 10 :** fft bruité.

![fft_chirp_noise](pictures/fft_chirp_noise.png) 
- **Figure 11 :** spectrogramme bruité.

 ![spect_chirp_noise](pictures/spectr_chirp_noise.png) 
### 2.3 Récepteur
 
#### 2.3.1 Démultiplexage fréquentiel
- Retour en bande de base (multiplication par exp(−j2π fk t)), filtre passe-bas (type, nombre de coefficients, fréquence de coupure : ...).
- Justification du filtre (rejet des sous-porteuses voisines).
 
#### 2.3.2 Dechirping et FFT
- Décimation par `sps = 50` (retour à fe = BW).
- Multiplication par le chirp descendant (conjugué du chirp de référence).
- FFT sur 128 points, position du pic = valeur du symbole.
- **Figure 11 :** signal après dechirping et pic FFT (avec/sans bruit).
 
#### 2.3.3 Décodage et logique P/S
- Symbole → 7 bits, concaténation des 4 voies, retrait du bourrage, reconstitution du fichier.
 
### 2.4 Résultats
 
#### 2.4.1 Canal parfait
- Nombre d'erreurs binaires : ...
- **Figure 12 :** signal binaire aléatoire émis et reçu (premiers bits).
- **Figure 13 :** image émise vs image reçue.
 
#### 2.4.2 Canal bruité
- **Figure 14 :** images reçues pour plusieurs SNR (par exemple 0, −5, −8, −10, −12 dB).
 
#### 2.4.3 Taux d'erreur binaire (BER)
- Méthode de mesure (nombre de bits testés, nombre de répétitions).
- **Figure 15 :** BER par sous-porteuse en fonction du SNR.
- Tableau récapitulatif :
 
| SNR (dB) | BER f0 | BER f1 | BER f2 | BER f3 |
|---|---|---|---|---|
| 0 | | | | |
| −5 | | | | |
| −10 | | | | |
| −15 | | | | |
 
- Analyse : seuil de décrochage, gain de traitement de l'étalement (10·log10(128) ≈ 21 dB), comparaison entre sous-porteuses, comparaison avec la théorie.
 
### 2.5 Conclusion de la partie I
 
---
 
## 3. Partie II : Implémentation sur radio logicielle
 
### 3.1 Matériel et architecture logicielle
- Matériel utilisé (USRP NI-2901 ou ADALM-PLUTO), antennes 868 MHz.
- Architecture d'un récepteur à conversion directe IQ (rappel : BPF, LNA, mélangeur IQ, LPF, ADC).
- Paramètres de la radio : fréquence porteuse 868 MHz, fe, gains TX/RX.
- Architecture du logiciel (schéma bloc, fichiers Python, bibliothèques utilisées).
 
### 3.2 Émetteur
 
#### 3.2.1 Structure de la trame
Schéma : `[ Préambule | Données (image) | CRC 8 ]`
 
| Champ | Contenu | Taille |
|---|---|---|
| Préambule | N chirps montants puis N chirps descendants sur chaque sous-porteuse | ... symboles |
| Données | flot binaire de l'image | ... bits |
| CRC 8 | contrôle d'intégrité (polynôme : ...) | 8 bits |
 
- Justification du choix du préambule (synchronisation, détection du début de trame).
- Calcul du CRC 8 (polynôme, valeur initiale, exemple).
 
#### 3.2.2 Génération du signal et injection sur les voies I/Q
- Signal en bande de base (I + jQ), normalisation de l'amplitude.
- Envoi sur la radio (fréquence porteuse 868 MHz, gain TX).
- **Figures :** signaux temporels (I, Q), spectre et spectrogramme de la trame émise.
 
### 3.3 Canal de transmission
- Configuration de la liaison (deux radios ou une radio à deux ports), distance entre antennes, puissance émise, gain en réception.
 
### 3.4 Récepteur
 
#### 3.4.1 Acquisition
- Réception des échantillons IQ, enregistrement dans un fichier.
- **Figures :** signaux temporels et spectre du signal reçu.
 
#### 3.4.2 Synchronisation
- Détection du début de trame par le préambule (corrélation avec chirps montants/descendants).
- Estimation de l'écart de fréquence (CFO) et de temps (STO) : méthode : ...
- **Figure :** résultat de la corrélation / détection du préambule.
 
#### 3.4.3 Démodulation et décodage
- Réutilisation de la chaîne de la partie I (démultiplexage, dechirping, FFT).
- Vérification du CRC.
- Reconstitution du fichier image.
 
### 3.5 Résultats
- Tableau des configurations testées :
 
| Configuration | Distance | Gain TX | Gain RX | SNR estimé | CRC OK ? | Erreurs binaires |
|---|---|---|---|---|---|---|
| 1 | | | | | | |
| 2 | | | | | | |
| 3 | | | | | | |
 
- **Figure :** image émise vs image reçue pour chaque configuration.
- Analyse : limites de la liaison, comparaison avec la simulation, problèmes rencontrés (décalage de fréquence entre oscillateurs, saturation, synchronisation...).
 
### 3.6 Conclusion de la partie II
 
---
 
## 4. Conclusion générale
- Bilan des résultats obtenus par rapport au cahier des charges.
- Difficultés rencontrées et solutions apportées.
- Améliorations possibles (codage correcteur d'erreurs, estimation de canal, plus de sous-porteuses, SF variable...).
 
---
 
## 5. Annexes
 
- **Annexe A :** code Python de la simulation (`emission.py`, démodulateur...).
- **Annexe B :** code Python de l'implémentation sur radio logicielle.
- **Annexe C :** figures complémentaires.
 
---
 
## Checklist avant rendu
 
- [ ] Toutes les figures sont légendées, numérotées et commentées dans le texte
- [ ] Axes avec unités (temps en ms, fréquence en kHz, SNR en dB)
- [ ] Signaux temporels, spectres (FFT) et spectrogrammes présents pour chaque forme d'onde
- [ ] BER par sous-porteuse en fonction du SNR (échelle semi-log)
- [ ] Image reçue conforme à l'image envoyée (canal parfait et bruité)
- [ ] Trame avec préambule et CRC 8 décrite
- [ ] Programme et architecture du logiciel détaillés (parties I et II)
- [ ] Sources citées (pysdr.org, documentation LoRa, etc.)
 