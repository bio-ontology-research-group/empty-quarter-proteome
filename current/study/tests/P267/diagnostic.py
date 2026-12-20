import run,math
def split(s,t):
 x,y=run.comp(s),run.comp(t)
 return -abs(x[-1]-y[-1]),-math.dist(x[:-1],y[:-1])
run.score=split
print('length, composition',run.report()[:4])
