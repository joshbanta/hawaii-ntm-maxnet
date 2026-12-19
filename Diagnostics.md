# Validation and collinearity diagnostics

## Mean and sample SD across four blocks

| species | scenario | folds | AUC_train | AUC_test | AUC_diff | COR | Kappa | TSS |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| M. abscessus | Climate only | 4 | 0.8367 ± 0.0186 | 0.8146 ± 0.1584 | 0.0221 ± 0.1536 | 0.0548 ± 0.0381 | 0.0083 ± 0.0068 | 0.5142 ± 0.3779 |
| M. chelonae | Climate only | 4 | 0.7702 ± 0.0154 | 0.7425 ± 0.1868 | 0.0278 ± 0.1975 | 0.0368 ± 0.0339 | 0.0039 ± 0.0055 | 0.3240 ± 0.3786 |
| M. chimaera | Climate only | 4 | 0.8805 ± 0.0068 | 0.8532 ± 0.1367 | 0.0273 ± 0.1330 | 0.0680 ± 0.0358 | 0.0132 ± 0.0077 | 0.5175 ± 0.3594 |
| M. gordonae | Climate only | 4 | 0.8116 ± 0.0349 | 0.8085 ± 0.1287 | 0.0030 ± 0.1090 | 0.0297 ± 0.0133 | 0.0026 ± 0.0020 | 0.4683 ± 0.3534 |
| M. abscessus | Climate + SPECTRE | 4 | 0.9419 ± 0.0115 | 0.8638 ± 0.1276 | 0.0781 ± 0.1164 | 0.0878 ± 0.0517 | 0.0155 ± 0.0092 | 0.5436 ± 0.3351 |
| M. chelonae | Climate + SPECTRE | 4 | 0.9383 ± 0.0144 | 0.8737 ± 0.0641 | 0.0647 ± 0.0581 | 0.0944 ± 0.0241 | 0.0148 ± 0.0054 | 0.5421 ± 0.1493 |
| M. chimaera | Climate + SPECTRE | 4 | 0.9505 ± 0.0158 | 0.9546 ± 0.0368 | -0.0041 ± 0.0308 | 0.1184 ± 0.0266 | 0.0161 ± 0.0068 | 0.6978 ± 0.1397 |
| M. gordonae | Climate + SPECTRE | 4 | 0.9141 ± 0.0225 | 0.9035 ± 0.0627 | 0.0107 ± 0.0519 | 0.0501 ± 0.0152 | 0.0041 ± 0.0012 | 0.4790 ± 0.3196 |

## Spatial fold allocation

| species | scenario | fold | train_occ | withheld_occ | train_background | evaluation_background | evaluable_test_occ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| M. abscessus | Climate only | 1 | 66 | 22 | 7512 | 10000 | 22 |
| M. abscessus | Climate only | 2 | 66 | 22 | 4584 | 10000 | 22 |
| M. abscessus | Climate only | 3 | 66 | 22 | 8802 | 10000 | 22 |
| M. abscessus | Climate only | 4 | 66 | 22 | 9102 | 10000 | 22 |
| M. chelonae | Climate only | 1 | 63 | 22 | 6166 | 10000 | 22 |
| M. chelonae | Climate only | 2 | 64 | 21 | 6053 | 10000 | 21 |
| M. chelonae | Climate only | 3 | 64 | 21 | 8650 | 10000 | 21 |
| M. chelonae | Climate only | 4 | 64 | 21 | 9131 | 10000 | 21 |
| M. chimaera | Climate only | 1 | 54 | 18 | 9584 | 10000 | 18 |
| M. chimaera | Climate only | 2 | 54 | 18 | 2512 | 10000 | 18 |
| M. chimaera | Climate only | 3 | 54 | 18 | 8867 | 10000 | 18 |
| M. chimaera | Climate only | 4 | 54 | 18 | 9037 | 10000 | 18 |
| M. gordonae | Climate only | 1 | 24 | 8 | 8004 | 10000 | 8 |
| M. gordonae | Climate only | 2 | 24 | 8 | 4352 | 10000 | 8 |
| M. gordonae | Climate only | 3 | 24 | 8 | 8826 | 10000 | 8 |
| M. gordonae | Climate only | 4 | 24 | 8 | 8818 | 10000 | 8 |
| M. abscessus | Climate + SPECTRE | 1 | 66 | 22 | 7512 | 10000 | 22 |
| M. abscessus | Climate + SPECTRE | 2 | 66 | 22 | 4584 | 10000 | 22 |
| M. abscessus | Climate + SPECTRE | 3 | 66 | 22 | 8802 | 10000 | 22 |
| M. abscessus | Climate + SPECTRE | 4 | 66 | 22 | 9102 | 10000 | 22 |
| M. chelonae | Climate + SPECTRE | 1 | 63 | 22 | 6166 | 10000 | 22 |
| M. chelonae | Climate + SPECTRE | 2 | 64 | 21 | 6053 | 10000 | 21 |
| M. chelonae | Climate + SPECTRE | 3 | 64 | 21 | 8650 | 10000 | 21 |
| M. chelonae | Climate + SPECTRE | 4 | 64 | 21 | 9131 | 10000 | 21 |
| M. chimaera | Climate + SPECTRE | 1 | 54 | 18 | 9584 | 10000 | 18 |
| M. chimaera | Climate + SPECTRE | 2 | 54 | 18 | 2512 | 10000 | 18 |
| M. chimaera | Climate + SPECTRE | 3 | 54 | 18 | 8867 | 10000 | 18 |
| M. chimaera | Climate + SPECTRE | 4 | 54 | 18 | 9037 | 10000 | 18 |
| M. gordonae | Climate + SPECTRE | 1 | 24 | 8 | 8004 | 10000 | 8 |
| M. gordonae | Climate + SPECTRE | 2 | 24 | 8 | 4352 | 10000 | 8 |
| M. gordonae | Climate + SPECTRE | 3 | 24 | 8 | 8826 | 10000 | 8 |
| M. gordonae | Climate + SPECTRE | 4 | 24 | 8 | 8818 | 10000 | 8 |

## Scores by fold

| species | scenario | fold | metric | value |
| --- | --- | --- | --- | --- |
| M. abscessus | Climate only | 1 | AUC_train | 0.864082115080518 |
| M. abscessus | Climate only | 2 | AUC_train | 0.829803268284944 |
| M. abscessus | Climate only | 3 | AUC_train | 0.82272451853229 |
| M. abscessus | Climate only | 4 | AUC_train | 0.830258750990458 |
| M. abscessus | Climate only | 1 | AUC_test | 0.90745 |
| M. abscessus | Climate only | 2 | AUC_test | 0.577709090909091 |
| M. abscessus | Climate only | 3 | AUC_test | 0.878845454545455 |
| M. abscessus | Climate only | 4 | AUC_test | 0.894495454545455 |
| M. abscessus | Climate only | 1 | AUC_diff | -0.0433678849194823 |
| M. abscessus | Climate only | 2 | AUC_diff | 0.252094177375853 |
| M. abscessus | Climate only | 3 | AUC_diff | -0.0561209360131651 |
| M. abscessus | Climate only | 4 | AUC_diff | -0.0642367035549962 |
| M. abscessus | Climate only | 1 | COR | 0.0789059888571693 |
| M. abscessus | Climate only | 2 | COR | -0.00204664141631053 |
| M. abscessus | Climate only | 3 | COR | 0.0698649899856354 |
| M. abscessus | Climate only | 4 | COR | 0.0723542411172102 |
| M. abscessus | Climate only | 1 | Kappa | 0.00952612486795701 |
| M. abscessus | Climate only | 2 | Kappa | -0.00150786881936991 |
| M. abscessus | Climate only | 3 | Kappa | 0.0111234146619483 |
| M. abscessus | Climate only | 4 | Kappa | 0.0139601393736102 |
| M. abscessus | Climate only | 1 | TSS | 0.655445454545454 |
| M. abscessus | Climate only | 2 | TSS | -0.048490909090909 |
| M. abscessus | Climate only | 3 | TSS | 0.686645454545455 |
| M. abscessus | Climate only | 4 | TSS | 0.7633 |
| M. chelonae | Climate only | 1 | AUC_train | 0.779070066776846 |
| M. chelonae | Climate only | 2 | AUC_train | 0.782388381794152 |
| M. chelonae | Climate only | 3 | AUC_train | 0.771338511560694 |
| M. chelonae | Climate only | 4 | AUC_train | 0.748167300952798 |
| M. chelonae | Climate only | 1 | AUC_test | 0.815663636363636 |
| M. chelonae | Climate only | 2 | AUC_test | 0.467880952380952 |
| M. chelonae | Climate only | 3 | AUC_test | 0.800080952380952 |
| M. chelonae | Climate only | 4 | AUC_test | 0.88617619047619 |
| M. chelonae | Climate only | 1 | AUC_diff | -0.0365935695867905 |
| M. chelonae | Climate only | 2 | AUC_diff | 0.314507429413199 |
| M. chelonae | Climate only | 3 | AUC_diff | -0.0287424408202587 |
| M. chelonae | Climate only | 4 | AUC_diff | -0.138008889523392 |
| M. chelonae | Climate only | 1 | COR | 0.052092608738477 |
| M. chelonae | Climate only | 2 | COR | -0.0132752248604666 |
| M. chelonae | Climate only | 3 | COR | 0.0474878614700592 |
| M. chelonae | Climate only | 4 | COR | 0.0610122927832852 |
| M. chelonae | Climate only | 1 | Kappa | 0.0081242549986781 |
| M. chelonae | Climate only | 2 | Kappa | -0.00417107078548215 |
| M. chelonae | Climate only | 3 | Kappa | 0.00501040282694155 |
| M. chelonae | Climate only | 4 | Kappa | 0.00659222818352335 |
| M. chelonae | Climate only | 1 | TSS | 0.473872727272727 |
| M. chelonae | Climate only | 2 | TSS | -0.2329 |
| M. chelonae | Climate only | 3 | TSS | 0.44202380952381 |
| M. chelonae | Climate only | 4 | TSS | 0.6129 |
| M. chimaera | Climate only | 1 | AUC_train | 0.87960837506956 |
| M. chimaera | Climate only | 2 | AUC_train | 0.872707301250295 |
| M. chimaera | Climate only | 3 | AUC_train | 0.889367149940061 |
| M. chimaera | Climate only | 4 | AUC_train | 0.880298689748728 |
| M. chimaera | Climate only | 1 | AUC_test | 0.951227777777778 |
| M. chimaera | Climate only | 2 | AUC_test | 0.655288888888889 |
| M. chimaera | Climate only | 3 | AUC_test | 0.869016666666667 |
| M. chimaera | Climate only | 4 | AUC_test | 0.937227777777778 |
| M. chimaera | Climate only | 1 | AUC_diff | -0.0716194027082174 |
| M. chimaera | Climate only | 2 | AUC_diff | 0.217418412361406 |
| M. chimaera | Climate only | 3 | AUC_diff | 0.0203504832733941 |
| M. chimaera | Climate only | 4 | AUC_diff | -0.0569290880290493 |
| M. chimaera | Climate only | 1 | COR | 0.097359006867188 |
| M. chimaera | Climate only | 2 | COR | 0.0184127789716342 |
| M. chimaera | Climate only | 3 | COR | 0.0655947754813329 |
| M. chimaera | Climate only | 4 | COR | 0.0906464025947785 |
| M. chimaera | Climate only | 1 | Kappa | 0.0172484693440979 |
| M. chimaera | Climate only | 2 | Kappa | 0.00200452989585141 |
| M. chimaera | Climate only | 3 | Kappa | 0.0146162212968504 |
| M. chimaera | Climate only | 4 | Kappa | 0.0190286022949947 |
| M. chimaera | Climate only | 1 | TSS | 0.737988888888889 |
| M. chimaera | Climate only | 2 | TSS | 0.0404111111111112 |
| M. chimaera | Climate only | 3 | TSS | 0.447855555555555 |
| M. chimaera | Climate only | 4 | TSS | 0.8437 |
| M. gordonae | Climate only | 1 | AUC_train | 0.830116191904048 |
| M. gordonae | Climate only | 2 | AUC_train | 0.76220703125 |
| M. gordonae | Climate only | 3 | AUC_train | 0.841101574892363 |
| M. gordonae | Climate only | 4 | AUC_train | 0.812800049141907 |
| M. gordonae | Climate only | 1 | AUC_test | 0.9016125 |
| M. gordonae | Climate only | 2 | AUC_test | 0.6436 |
| M. gordonae | Climate only | 3 | AUC_test | 0.7694375 |
| M. gordonae | Climate only | 4 | AUC_test | 0.91948125 |
| M. gordonae | Climate only | 1 | AUC_diff | -0.0714963080959521 |
| M. gordonae | Climate only | 2 | AUC_diff | 0.11860703125 |
| M. gordonae | Climate only | 3 | AUC_diff | 0.0716640748923635 |
| M. gordonae | Climate only | 4 | AUC_diff | -0.106681200858093 |
| M. gordonae | Climate only | 1 | COR | 0.0398860028694233 |
| M. gordonae | Climate only | 2 | COR | 0.0119386949129678 |
| M. gordonae | Climate only | 3 | COR | 0.0272823568448567 |
| M. gordonae | Climate only | 4 | COR | 0.0398574202462816 |
| M. gordonae | Climate only | 1 | Kappa | 0.00378796031250655 |
| M. gordonae | Climate only | 2 | Kappa | -0.000377969342702545 |
| M. gordonae | Climate only | 3 | Kappa | 0.00304248070638924 |
| M. gordonae | Climate only | 4 | Kappa | 0.00401243243137202 |
| M. gordonae | Climate only | 1 | TSS | 0.704 |
| M. gordonae | Climate only | 2 | TSS | -0.0389 |
| M. gordonae | Climate only | 3 | TSS | 0.4923 |
| M. gordonae | Climate only | 4 | TSS | 0.7159 |
| M. abscessus | Climate + SPECTRE | 1 | AUC_train | 0.949620001936296 |
| M. abscessus | Climate + SPECTRE | 2 | AUC_train | 0.924847294938918 |
| M. abscessus | Climate + SPECTRE | 3 | AUC_train | 0.946919777185626 |
| M. abscessus | Climate + SPECTRE | 4 | AUC_train | 0.946230598669623 |
| M. abscessus | Climate + SPECTRE | 1 | AUC_test | 0.964072727272727 |
| M. abscessus | Climate + SPECTRE | 2 | AUC_test | 0.678195454545454 |
| M. abscessus | Climate + SPECTRE | 3 | AUC_test | 0.887468181818182 |
| M. abscessus | Climate + SPECTRE | 4 | AUC_test | 0.925509090909091 |
| M. abscessus | Climate + SPECTRE | 1 | AUC_diff | -0.0144527253364314 |
| M. abscessus | Climate + SPECTRE | 2 | AUC_diff | 0.246651840393463 |
| M. abscessus | Climate + SPECTRE | 3 | AUC_diff | 0.059451595367444 |
| M. abscessus | Climate + SPECTRE | 4 | AUC_diff | 0.0207215077605322 |
| M. abscessus | Climate + SPECTRE | 1 | COR | 0.136711745351431 |
| M. abscessus | Climate + SPECTRE | 2 | COR | 0.0159803311695348 |
| M. abscessus | Climate + SPECTRE | 3 | COR | 0.0889230970734493 |
| M. abscessus | Climate + SPECTRE | 4 | COR | 0.109712090601641 |
| M. abscessus | Climate + SPECTRE | 1 | Kappa | 0.0186063116259328 |
| M. abscessus | Climate + SPECTRE | 2 | Kappa | 0.00260429520457541 |
| M. abscessus | Climate + SPECTRE | 3 | Kappa | 0.0166773216564523 |
| M. abscessus | Climate + SPECTRE | 4 | Kappa | 0.0241229174740645 |
| M. abscessus | Climate + SPECTRE | 1 | TSS | 0.775145454545455 |
| M. abscessus | Climate + SPECTRE | 2 | TSS | 0.0515636363636363 |
| M. abscessus | Climate + SPECTRE | 3 | TSS | 0.614227272727273 |
| M. abscessus | Climate + SPECTRE | 4 | TSS | 0.733636363636364 |
| M. chelonae | Climate + SPECTRE | 1 | AUC_train | 0.939138851561816 |
| M. chelonae | Climate + SPECTRE | 2 | AUC_train | 0.917780955724434 |
| M. chelonae | Climate + SPECTRE | 3 | AUC_train | 0.949535765895954 |
| M. chelonae | Climate + SPECTRE | 4 | AUC_train | 0.946901352535319 |
| M. chelonae | Climate + SPECTRE | 1 | AUC_test | 0.923236363636364 |
| M. chelonae | Climate + SPECTRE | 2 | AUC_test | 0.808128571428571 |
| M. chelonae | Climate + SPECTRE | 3 | AUC_test | 0.829404761904762 |
| M. chelonae | Climate + SPECTRE | 4 | AUC_test | 0.933866666666667 |
| M. chelonae | Climate + SPECTRE | 1 | AUC_diff | 0.0159024879254526 |
| M. chelonae | Climate + SPECTRE | 2 | AUC_diff | 0.109652384295863 |
| M. chelonae | Climate + SPECTRE | 3 | AUC_diff | 0.120131003991192 |
| M. chelonae | Climate + SPECTRE | 4 | AUC_diff | 0.0130346858686526 |
| M. chelonae | Climate + SPECTRE | 1 | COR | 0.116331614451972 |
| M. chelonae | Climate + SPECTRE | 2 | COR | 0.0692397526398388 |
| M. chelonae | Climate + SPECTRE | 3 | COR | 0.0783894979729999 |
| M. chelonae | Climate + SPECTRE | 4 | COR | 0.113528937112682 |
| M. chelonae | Climate + SPECTRE | 1 | Kappa | 0.0111274599109864 |
| M. chelonae | Climate + SPECTRE | 2 | Kappa | 0.0127742020228553 |
| M. chelonae | Climate + SPECTRE | 3 | Kappa | 0.0126706295715574 |
| M. chelonae | Climate + SPECTRE | 4 | Kappa | 0.0228073179363779 |
| M. chelonae | Climate + SPECTRE | 1 | TSS | 0.654090909090909 |
| M. chelonae | Climate + SPECTRE | 2 | TSS | 0.396409523809524 |
| M. chelonae | Climate + SPECTRE | 3 | TSS | 0.431428571428571 |
| M. chelonae | Climate + SPECTRE | 4 | TSS | 0.68662380952381 |
| M. chimaera | Climate + SPECTRE | 1 | AUC_train | 0.961326361837631 |
| M. chimaera | Climate + SPECTRE | 2 | AUC_train | 0.92705384524652 |
| M. chimaera | Climate + SPECTRE | 3 | AUC_train | 0.956501217581628 |
| M. chimaera | Climate + SPECTRE | 4 | AUC_train | 0.957143266980602 |
| M. chimaera | Climate + SPECTRE | 1 | AUC_test | 0.980605555555556 |
| M. chimaera | Climate + SPECTRE | 2 | AUC_test | 0.926411111111111 |
| M. chimaera | Climate + SPECTRE | 3 | AUC_test | 0.919766666666667 |
| M. chimaera | Climate + SPECTRE | 4 | AUC_test | 0.99175 |
| M. chimaera | Climate + SPECTRE | 1 | AUC_diff | -0.0192791937179249 |
| M. chimaera | Climate + SPECTRE | 2 | AUC_diff | 0.000642734135409384 |
| M. chimaera | Climate + SPECTRE | 3 | AUC_diff | 0.0367345509149615 |
| M. chimaera | Climate + SPECTRE | 4 | AUC_diff | -0.0346067330193977 |
| M. chimaera | Climate + SPECTRE | 1 | COR | 0.14449791176782 |
| M. chimaera | Climate + SPECTRE | 2 | COR | 0.0977067713119001 |
| M. chimaera | Climate + SPECTRE | 3 | COR | 0.0934150629624323 |
| M. chimaera | Climate + SPECTRE | 4 | COR | 0.138042644315176 |
| M. chimaera | Climate + SPECTRE | 1 | Kappa | 0.0136122841876486 |
| M. chimaera | Climate + SPECTRE | 2 | Kappa | 0.0262236480592562 |
| M. chimaera | Climate + SPECTRE | 3 | Kappa | 0.0128294240466116 |
| M. chimaera | Climate + SPECTRE | 4 | Kappa | 0.0116975215009031 |
| M. chimaera | Climate + SPECTRE | 1 | TSS | 0.7934 |
| M. chimaera | Climate + SPECTRE | 2 | TSS | 0.490855555555556 |
| M. chimaera | Climate + SPECTRE | 3 | TSS | 0.739944444444444 |
| M. chimaera | Climate + SPECTRE | 4 | TSS | 0.7671 |
| M. gordonae | Climate + SPECTRE | 1 | AUC_train | 0.92101345160753 |
| M. gordonae | Climate + SPECTRE | 2 | AUC_train | 0.88067746629902 |
| M. gordonae | Climate + SPECTRE | 3 | AUC_train | 0.926743428506685 |
| M. gordonae | Climate + SPECTRE | 4 | AUC_train | 0.928158312542527 |
| M. gordonae | Climate + SPECTRE | 1 | AUC_test | 0.94920625 |
| M. gordonae | Climate + SPECTRE | 2 | AUC_test | 0.8428875 |
| M. gordonae | Climate + SPECTRE | 3 | AUC_test | 0.8564875 |
| M. gordonae | Climate + SPECTRE | 4 | AUC_test | 0.9652625 |
| M. gordonae | Climate + SPECTRE | 1 | AUC_diff | -0.0281927983924705 |
| M. gordonae | Climate + SPECTRE | 2 | AUC_diff | 0.0377899662990197 |
| M. gordonae | Climate + SPECTRE | 3 | AUC_diff | 0.0702559285066848 |
| M. gordonae | Climate + SPECTRE | 4 | AUC_diff | -0.0371041874574733 |
| M. gordonae | Climate + SPECTRE | 1 | COR | 0.0604739010373089 |
| M. gordonae | Climate + SPECTRE | 2 | COR | 0.0403637972086962 |
| M. gordonae | Climate + SPECTRE | 3 | COR | 0.034216103303916 |
| M. gordonae | Climate + SPECTRE | 4 | COR | 0.0654410842148523 |
| M. gordonae | Climate + SPECTRE | 1 | Kappa | 0.00507858806581841 |
| M. gordonae | Climate + SPECTRE | 2 | Kappa | 0.00421516090722159 |
| M. gordonae | Climate + SPECTRE | 3 | Kappa | 0.00234265343776982 |
| M. gordonae | Climate + SPECTRE | 4 | Kappa | 0.00475054863414598 |
| M. gordonae | Climate + SPECTRE | 1 | TSS | 0.7615 |
| M. gordonae | Climate + SPECTRE | 2 | TSS | 0.1819 |
| M. gordonae | Climate + SPECTRE | 3 | TSS | 0.2234 |
| M. gordonae | Climate + SPECTRE | 4 | TSS | 0.7491 |

## Climate-only VIFs

| Predictor_ID | Predictor | M_abscessus | M_chelonae | M_chimaera | M_gordonae | Max_VIF |
| --- | --- | --- | --- | --- | --- | --- |
| BIO1 | Annual mean temperature | 1.4088 | 1.4088 | 1.4088 | 1.4088 | 1.4088 |
| BIO3 | Isothermality | 2.2383 | 2.2383 | 2.2383 | 2.2383 | 2.2383 |
| BIO4 | Temperature seasonality | 2.0161 | 2.0161 | 2.0161 | 2.0161 | 2.0161 |
| BIO12 | Annual precipitation | 2.0446 | 2.0446 | 2.0446 | 2.0446 | 2.0446 |
| BIO15 | Precipitation seasonality | 1.3014 | 1.3014 | 1.3014 | 1.3014 | 1.3014 |

## Combined-model VIFs

| Predictor_ID | Predictor | M_abscessus | M_chelonae | M_chimaera | M_gordonae | Max_VIF |
| --- | --- | --- | --- | --- | --- | --- |
| BIO1 | Annual mean temperature | 2.0058 | 2.0058 | 2.0058 | 2.0058 | 2.0058 |
| BIO3 | Isothermality | 2.5836 | 2.5836 | 2.5836 | 2.5836 | 2.5836 |
| BIO4 | Temperature seasonality | 2.3008 | 2.3008 | 2.3008 | 2.3008 | 2.3008 |
| BIO12 | Annual precipitation | 2.2478 | 2.2478 | 2.2478 | 2.2478 | 2.2478 |
| BIO15 | Precipitation seasonality | 1.349 | 1.349 | 1.349 | 1.349 | 1.349 |
| S2 | Hazard potential | 1.1363 | 1.1363 | 1.1363 | 1.1363 | 1.1363 |
| S4 | Built area | 1.9084 | 1.9084 | 1.9084 | 1.9084 | 1.9084 |
| S5 | Road density | 2.7672 | 2.7672 | 2.7672 | 2.7672 | 2.7672 |
| S6 | Anthropogenic footprint | 1.5362 | 1.5362 | 1.5362 | 1.5362 | 1.5362 |
| S10 | Fire occurrence | 1.0353 | 1.0353 | 1.0353 | 1.0353 | 1.0353 |
| S12 | Cropland cover, IIASA | 1.1742 | 1.1742 | 1.1742 | 1.1742 | 1.1742 |
| S13 | Livestock biomass | 1.2516 | 1.2516 | 1.2516 | 1.2516 | 1.2516 |
| S14 | Forest loss | 1.0955 | 1.0955 | 1.0955 | 1.0955 | 1.0955 |
| S17 | NPP carbon percentage | 2.4072 | 2.4072 | 2.4072 | 2.4072 | 2.4072 |
| S20 | Temperature trend | 3.4678 | 3.4678 | 3.4678 | 3.4678 | 3.4678 |

