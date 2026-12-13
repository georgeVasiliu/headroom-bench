import re
s=open('search.c').read()
s=s.replace("""    if(bj<0){ /* all tabu: pick random */
      bj=irand(N); bestd=deltaE(bj);
    }
    applyFlip(bj);""","""    if(bj<0){ /* all tabu: pick random */
      bj=irand(N); bestd=deltaE(bj);
    } else { bestd=deltaE(bj); }
    applyFlip(bj);""")
open('search.c','w').write(s)
