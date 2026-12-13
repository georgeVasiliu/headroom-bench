s = open('/work/beam6.c').read()
bad = 'fprintf(f,"%d %d %d\n", v%7,(v/7)%8, v/56); }'
good = 'fprintf(f,"%d %d %d' + chr(92) + 'n", v%7,(v/7)%8, v/56); }'
if bad in s:
    s = s.replace(bad, good)
    print("fixed")
open('/work/beam6.c','w').write(s)
