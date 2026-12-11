# Tests de ```qui_a_ecrit.py``` sur ```Test_Jerome.pdf``` pour $k = 2,4,8,16$

## 1. $k = 2$
  Apprentissage (k = 2, toutes les pages) :
  Henry      2 document(s) : Henry.pdf, Henry_commun.pdf
  Jean       2 document(s) : Jean.pdf, Jean_commun.pdf
  Jerome     2 document(s) : Jerome.pdf, Jerome_commun.pdf
  Victor     2 document(s) : Victor.pdf, Victor_commun.pdf

Page : Test_Jerome.pdf — 5 lignes, 356 fenêtres

  scripteur   résidu moyen  lignes gagnées  fenêtres gagnées
  Jerome            0.6639             80 %               38 %
  Henry             0.6700              0 %               30 %
  Jean              0.6822             20 %               24 %
  Victor            0.6832              0 %                8 %

==> Écrit par Jerome (résidu 0.9 % plus petit que pour Henry, 80 % des lignes).
    Écart très faible : décision peu sûre.

## 2. $k = 4$
Apprentissage (k = 4, toutes les pages) :
  Henry      2 document(s) : Henry.pdf, Henry_commun.pdf
  Jean       2 document(s) : Jean.pdf, Jean_commun.pdf
  Jerome     2 document(s) : Jerome.pdf, Jerome_commun.pdf
  Victor     2 document(s) : Victor.pdf, Victor_commun.pdf

Page : Test_Jerome.pdf — 5 lignes, 356 fenêtres

  scripteur   résidu moyen  lignes gagnées  fenêtres gagnées
  Jerome            0.6061             80 %               53 %
  Henry             0.6340              0 %               26 %
  Jean              0.6439             20 %               13 %
  Victor            0.6581              0 %                8 %

==> Écrit par Jerome (résidu 4.6 % plus petit que pour Henry, 80 % des lignes)

## 3. $k = 8$
Apprentissage (k = 8, toutes les pages) :
  Henry      2 document(s) : Henry.pdf, Henry_commun.pdf
  Jean       2 document(s) : Jean.pdf, Jean_commun.pdf
  Jerome     2 document(s) : Jerome.pdf, Jerome_commun.pdf
  Victor     2 document(s) : Victor.pdf, Victor_commun.pdf

Page : Test_Jerome.pdf — 5 lignes, 356 fenêtres

  scripteur   résidu moyen  lignes gagnées  fenêtres gagnées
  Jerome            0.5269            100 %               67 %
  Henry             0.5466              0 %               23 %
  Jean              0.5857              0 %                5 %
  Victor            0.5973              0 %                5 %

==> Écrit par Jerome (résidu 3.7 % plus petit que pour Henry, 100 % des lignes).

## 4. $k = 16$
Apprentissage (k = 16, toutes les pages) :
  Henry      2 document(s) : Henry.pdf, Henry_commun.pdf
  Jean       2 document(s) : Jean.pdf, Jean_commun.pdf
  Jerome     2 document(s) : Jerome.pdf, Jerome_commun.pdf
  Victor     2 document(s) : Victor.pdf, Victor_commun.pdf

Page : Test_Jerome.pdf — 5 lignes, 356 fenêtres

  scripteur   résidu moyen  lignes gagnées  fenêtres gagnées
  Jerome            0.4505            100 %               71 %
  Henry             0.4740              0 %               22 %
  Jean              0.5108              0 %                4 %
  Victor            0.5373              0 %                3 %

==> Écrit par Jerome (résidu 5.2 % plus petit que pour Henry, 100 % des lignes).
