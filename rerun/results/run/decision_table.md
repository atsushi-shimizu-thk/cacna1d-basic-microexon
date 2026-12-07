# Decision table (real run)

Rule: agree = ML state in the Sankoff set and P >= 0.70 on the time tree; ambiguous = in the set, P < 0.70; disagree = another state has the highest P.

| node | coding | model | Sankoff MPR set | source of the set | ML state (time tree) | P (time tree) | ML state (unit lengths) | P (unit lengths) | P of the time-tree state on unit lengths | all marginal P (time tree) | other model (coding A) | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Teleostei | A (position 5: K / notK) | ER | {K} | all-K flag (outside Theria): {K} | K | 1.0000 | K | 1.0000 | 1.0000 | K=1.000; notK=0.000 | ARD: K P=1.000 | agree |
| Sarcopterygii | A (position 5: K / notK) | ER | {K} | pos5.key_nodes: {K} | K | 1.0000 | K | 1.0000 | 1.0000 | K=1.000; notK=0.000 | ARD: K P=0.999 | agree |
| Tetrapoda | A (position 5: K / notK) | ER | {K} | pos5.key_nodes: {K} | K | 0.9999 | K | 1.0000 | 1.0000 | K=1.000; notK=0.000 | ARD: K P=0.998 | agree |
| Amniota | A (position 5: K / notK) | ER | {K} | pos5.key_nodes: {K} | K | 0.9987 | K | 0.9995 | 0.9995 | K=0.999; notK=0.001 | ARD: K P=0.991 | agree |
| Mammalia | A (position 5: K / notK) | ER | {K} | pos5.key_nodes: {K} | K | 0.7739 | K | 0.9791 | 0.9791 | K=0.774; notK=0.226 | ARD: K P=0.587 | agree |
| Theria | A (position 5: K / notK) | ER | {notK} | pos5.key_nodes: {Q} | notK | 0.9327 | notK | 0.9791 | 0.9791 | K=0.067; notK=0.933 | ARD: notK P=0.965 | agree |
| Marsupialia | A (position 5: K / notK) | ER | {notK} | pos5.key_nodes: {Q} | notK | 0.9997 | notK | 0.9996 | 0.9996 | K=0.000; notK=1.000 | ARD: notK P=1.000 | agree |
| Placentalia | A (position 5: K / notK) | ER | {notK} | pos5.key_nodes: {Q} | notK | 1.0000 | notK | 0.9995 | 0.9995 | K=0.000; notK=1.000 | ARD: notK P=1.000 | agree |
| Cetacea | A (position 5: K / notK) | ER | {notK} | pos5.key_nodes: {Q} | notK | 1.0000 | notK | 1.0000 | 1.0000 | K=0.000; notK=1.000 | ARD: notK P=1.000 | agree |
| Delphinidae | A (position 5: K / notK) | ER | {K} | pos5.key_nodes: {K} | K | 0.9999 | K | 0.9795 | 0.9795 | K=1.000; notK=0.000 | ARD: K P=1.000 | agree |
| Teleostei | B (net charge, ordered) | ORD | {+2} | net.ordered: {+2} | +2 | 0.9507 | +2 | 0.9741 | 0.9741 | -1=0.000; 0=0.000; +1=0.027; +2=0.951; +3=0.022; +4=0.000 |  | agree |
| Sarcopterygii | B (net charge, ordered) | ORD | {+2} | net.ordered: {+2} | +2 | 0.7897 | +2 | 0.8346 | 0.8346 | -1=0.000; 0=0.000; +1=0.032; +2=0.790; +3=0.177; +4=0.001 |  | agree |
| Tetrapoda | B (net charge, ordered) | ORD | {+2} | net.ordered: {+2} | +2 | 0.7607 | +2 | 0.8625 | 0.8625 | -1=0.000; 0=0.000; +1=0.020; +2=0.761; +3=0.218; +4=0.001 |  | agree |
| Amniota | B (net charge, ordered) | ORD | {+2} | net.ordered: {+2} | +2 | 0.7243 | +2 | 0.8001 | 0.8001 | -1=0.000; 0=0.000; +1=0.033; +2=0.724; +3=0.240; +4=0.003 |  | agree |
| Mammalia | B (net charge, ordered) | ORD | {+1,+2} | net.ordered: {+1,+2} | +1 | 0.6247 | +1 | 0.6160 | 0.6160 | -1=0.000; 0=0.286; +1=0.625; +2=0.088; +3=0.001; +4=0.000 |  | ambiguous |
| Theria | B (net charge, ordered) | ORD | {0} | net.ordered: {0} | 0 | 0.7493 | 0 | 0.8563 | 0.8563 | -1=0.002; 0=0.749; +1=0.244; +2=0.005; +3=0.000; +4=0.000 |  | agree |
| Marsupialia | B (net charge, ordered) | ORD | {0} | net.ordered: {0} | 0 | 0.9537 | 0 | 0.9733 | 0.9733 | -1=0.040; 0=0.954; +1=0.006; +2=0.000; +3=0.000; +4=0.000 |  | agree |
| Placentalia | B (net charge, ordered) | ORD | {0} | net.ordered: {0} | 0 | 0.9992 | 0 | 0.9806 | 0.9806 | -1=0.000; 0=0.999; +1=0.001; +2=0.000; +3=0.000; +4=0.000 |  | agree |
| Cetacea | B (net charge, ordered) | ORD | {0} | net.ordered: {0} | 0 | 1.0000 | 0 | 0.9965 | 0.9965 | -1=0.000; 0=1.000; +1=0.000; +2=0.000; +3=0.000; +4=0.000 |  | agree |
| Delphinidae | B (net charge, ordered) | ORD | {+1} | net.ordered: {+1} | +1 | 0.9997 | +1 | 0.9055 | 0.9055 | -1=0.000; 0=0.000; +1=1.000; +2=0.000; +3=0.000; +4=0.000 |  | agree |
