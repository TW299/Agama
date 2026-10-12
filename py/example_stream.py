import agama
import numpy
import matplotlib.pyplot as plt
agama.setUnits(length=1,velocity=1,mass=1e5)
Vc=220
Rc=0.1
qZ=0.9
pot=agama.Potential(type="LogarithmicMod",v0=Vc,scaleRadius=Rc,q=qZ,Lm=1000)
TG=agama.TorusGenerator(pot,tol=.5e-4)
#Progenitor actions from Bovy 2014
JP=[288.5,897.6,3173.7]
TP=TG.fitTorus(JP)
TrP=2*numpy.pi/TP.freqs[0];
posvelperi=TP.fromAngles([0,0,0])
posvelapo=TP.fromAngles([numpy.pi,0,0])
posvelzmax=TP.fromAngles([numpy.pi,.5*numpy.pi,0])
#dispersion from Bovy 2014 cluster dispersion 
sigCluster = 0.365
DJr = sigCluster*(abs(posvelapo[0])-abs(posvelperi[0]))/numpy.pi
DJz = sigCluster*2*(posvelzmax[2])/numpy.pi
DJphi = sigCluster*abs(posvelperi[0])
print(DJr,DJz,DJphi)
#converts Kpc/kms to Gyr
conv=0.9777922216807892

toMyr=conv*1e3

DT = 30/toMyr
theta0=numpy.array([0,numpy.pi,0])
Np=1000
Nperi=10
t0=(Nperi+.2)*TrP
total=(Nperi)*TrP
print("th:",theta0+TP.freqs*t0,TP.freqs,TP.J)
print(TP.fromAngles(theta0+TP.freqs*t0))
Xs=numpy.zeros(2*Np)
Ys=numpy.zeros(2*Np)
Zs=numpy.zeros(2*Np)
for krep in range(-1,2,2):
    nr=5
    nz=5
    np=5
    Jr=numpy.zeros(nr)
    Jz=numpy.zeros(nz)
    Jp=numpy.zeros(np)
    Joff=[krep*.7*DJr, krep*1.5*DJz, krep*5*DJphi]
    for i in range(nr):
        Jr[i]=JP[0]+Joff[0]+(i-nr//2)*DJr
    for i in range(nz):
        Jz[i]=JP[1]+Joff[1]+(i-nz//2)*DJz
    for i in range(np):
        Jp[i]=JP[2]+Joff[2]+(i-np//2)*DJphi
    Tg3=agama.TorusGrid3(Jr,Jz,Jp,TorusGenerator=TG)
    for i in range(0,Np,2):
        r=numpy.random.normal(0,1,8)
        for j in range(2):
            ip=int((krep+1)/2)*Np+i+j;
            dJphi=DJphi*r[3*j+2]
            fac=.25*(3.5+krep*dJphi/DJphi)
            Jval=[JP[0]+Joff[0]+fac*DJr*r[3*j],
                    JP[1]+Joff[1]+fac*DJz*r[3*j+1],
                    JP[2]+Joff[2]+dJphi]
            T=Tg3.Torus(Jval)
            n=int(total*numpy.random.rand()/TrP) #index of release peri
            ts=n*TrP+DT*r[3*j+3] #release time
            rv3=numpy.random.normal(0,1,3)
            dtheta=rv3*numpy.pi/1000
            theta=theta0+dtheta+TP.freqs*ts+T.freqs*(t0-ts)
            (Xs[ip],Ys[ip],Zs[ip])=T.fromAngles(theta)[0:3]
#plt.scatter(Xs,Zs,s=1)
plt.scatter(Xs,Zs,s=1)
plt.xlabel("$X (kpc)$")
plt.ylabel("$Z (kpc)$")
plt.show()
    
    
