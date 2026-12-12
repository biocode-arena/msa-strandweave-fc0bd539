#!/usr/bin/env python3
"""Generate reversible evolutionary score tables from published Gonnet data.
Pure Python; this is an offline build step, independent of input FASTA files.
"""
from pathlib import Path
import math
import re
root = Path(__file__).resolve().parent
text = (root/'matrices.h').read_text()
block = re.search(r'GONNET\[20\]\[20\]=\{(.*?)\};', text, re.S).group(1)
rows = [[float(x.strip().rstrip('f')) for x in row.split(',')]
        for row in re.findall(r'\{([^{}]+)\}', block)]
n=20
rows=[row[:i+1] for i,row in enumerate(rows)]
s=[[0.]*n for _ in range(n)]
for i,row in enumerate(rows):
 for j,v in enumerate(row):s[i][j]=s[j][i]=v
r=[[10**(v/10) for v in row] for row in s]
# Pivoted elimination solves R p = 1 for the reversible stationary frequencies.
a=[row[:]+[1.] for row in r]
for i in range(n):
 k=max(range(i,n),key=lambda k:abs(a[k][i]));a[k],a[i]=a[i],a[k]
 den=a[i][i];a[i]=[x/den for x in a[i]]
 for k in range(n):
  if k!=i:
   f=a[k][i];a[k]=[x-f*y for x,y in zip(a[k],a[i])]
p=[row[-1] for row in a];p=[x/sum(p) for x in p]

a=[[math.sqrt(p[i]*p[j])*r[i][j] for j in range(n)] for i in range(n)]
v=[[float(i==j) for j in range(n)] for i in range(n)]
# Jacobi diagonalization of the symmetric reversible transition representation.
for _ in range(10000):
 i,j=max(((i,j) for i in range(n) for j in range(i+1,n)),key=lambda ij:abs(a[ij[0]][ij[1]]))
 if abs(a[i][j])<1e-13:break
 theta=.5*math.atan2(2*a[i][j],a[j][j]-a[i][i]);c=math.cos(theta);t=math.sin(theta)
 ai,aj=a[i][i],a[j][j];z=a[i][j]
 a[i][i]=c*c*ai-2*t*c*z+t*t*aj;a[j][j]=t*t*ai+2*t*c*z+c*c*aj;a[i][j]=a[j][i]=0.
 for k in range(n):
  if k!=i and k!=j:
   ki,kj=a[k][i],a[k][j];a[k][i]=a[i][k]=c*ki-t*kj;a[k][j]=a[j][k]=t*ki+c*kj
  vi,vj=v[k][i],v[k][j];v[k][i]=c*vi-t*vj;v[k][j]=t*vi+c*vj
w=[a[i][i] for i in range(n)];scale=max(w)
out='// Fractional-power score models derived from AAindex GONG920101.\n'
for distance in [120,160,200]:
 exp=[max(x/scale,1e-12)**(distance/250) for x in w]
 matrix=[[10*math.log10(max(sum(v[i][k]*exp[k]*v[j][k] for k in range(n))/math.sqrt(p[i]*p[j]),1e-9)) for j in range(n)] for i in range(n)]
 out+='static const float GONNET'+str(distance)+'[20][20]={\n'+',\n'.join('{'+','.join(f'{x:.5f}f' for x in row)+'}' for row in matrix)+'};\n'

(root/'evolution.h').write_text(out)
