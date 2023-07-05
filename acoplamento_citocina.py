import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import odeint, solve_ivp
from resolve_simune_citocina import modelo, resolve_imune, imune_parameters, imune_init_cond
from resolve_cv import resolveCV

# -----------------------------------------------------------------------------

if __name__ == "__main__":

  # parametros e condicoes iniciais do imune
  pars = imune_parameters(caso=0)
  y0_imune = imune_init_cond()

  # adiciona algumas condicoes iniciais nos parametros
  pars['Ap0']  = y0_imune[1] # Ap0
  pars['ThN0'] = y0_imune[4] # ThN0
  pars['TkN0'] = y0_imune[6] # TkN0
  pars['B0']   = y0_imune[8] # B0

  # parametros e condicoes iniciais do cardio
  y0cv = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

  # tempo total de simulacao do acoplamento
  tf = 120.0 #dias
  dt = 1.0 #dia 
  N = int(tf/dt)

  # janela de tempo para resolver o sistema cardiovascular
  dcv = 5.0 #dias
  tcv = np.arange(0.0, tf+dcv, dcv)
  sol = np.zeros(N)
  t = np.zeros(N)
  
  y1_anteriores = []
  yimune_anteriores = []

  tt = np.array(y0_imune)
  tt = tt.reshape(15,1)

  teste = np.hstack( ( tt, ) )

  # CV 1
  pCovid = {}
  pCovid['krs'] = 1.0
  pCovid['krp'] = 1.0 
  pCovid['kt'] = 1.0
  pCovid['kea'] = 1.0
  print(pCovid)

  print("Resolvendo o Modelo Cardiovascular passo: ", 0)
  y1cv = resolveCV(pCovid, 0.0, y0cv, step = 0)
  y0cv = y1cv.copy()

  for i in range(len(tcv)-1):

    # -------------------------------------------------------------------------
    # Sistema Imune
    # -------------------------------------------------------------------------
    t_inicial = tcv[i] 
    t_final = tcv[i+1] 
    t_span = [t_inicial, t_final]

    #print(t_span)

    #Janela de tempo para resolver o sistema imune
    tsi = np.arange(t_inicial, t_final + dt, dt) 
    nt = len(tsi) - 1
    
    print("Resolvendo o Modelo do Sistema Imune nos tempos: ", tsi)

    y1_imune = resolve_imune(pars, t_span, y0_imune)    
    y0_imune = (y1_imune.y[:,-1]).copy()
    
    y1_anteriores.append(y1_imune.y[14,:])
    # yimune_anteriores.append(y1_imune.y[:,:])
    
    teste = np.hstack( (teste, y1_imune.y[:,:]) )
    #print(np.shape(teste))
    #print( np.shape( y1_imune.y) )

    citocina = y1_anteriores[-1]
    C = citocina[-1]
    print(' Citocina',C)
    
    # Calcula parametros do efeito do covid
    Cmax = 12 #pg/mL
    pCovid['krs'] = 1.0
    pCovid['krp'] = 1.0 + C/Cmax * 1.75 #resistencia pulmonar
    pCovid['kt'] = 1.0 - C/Cmax * 0.25 #frequencia cardiaca
    pCovid['kea'] = 1.0 - C/Cmax * 0.3 #elastancia
    print(' ', pCovid)

    # -------------------------------------------------------------------------
    # Sistema CV
    # -------------------------------------------------------------------------
    print("Resolvendo o Modelo Cardiovascular passo: ", i+1)
    y1cv = resolveCV(pCovid, t_final, y0cv, step = i+1)
    y0cv = y1cv.copy()
   
#print(yimune_anteriores)
ymat = np.array( yimune_anteriores )
#print(np.shape(ymat))
  
#Plotando dados Sistema Cardiovascular
# ler os 6 arquivos e plotar todos

nc = int(tf / dcv)
for i in range(nc+1):
  #print(i)
  data = np.loadtxt('outputs_cv_%2d.txt' % i)

  Vlv = data[:,8]
  Plv = data[:,16]
  Vrv = data[:,7]
  Prv = data[:,15]

  if(i==0):
    plt.plot(Vlv, Plv, label ='Paciente normal') 
  else:
    plt.plot(Vlv, Plv, label ='Janela %2d' % (i))

plt.xlabel('Vlv [mL]')
plt.ylabel('Plv [mmHg]')
plt.tight_layout()
plt.legend()
plt.title('Pressão x Volume do ventículo esquerdo')
plt.savefig('pv_loop_left')
plt.show()

for i in range(nc+1):
  #print(i)
  data = np.loadtxt('outputs_cv_%2d.txt' % i)

  Vlv = data[:,8]
  Plv = data[:,16]
  Vrv = data[:,7]
  Prv = data[:,15]

  if(i==0):
    plt.plot(Vrv, Prv, label ='Paciente normal')
  else:
     plt.plot(Vrv, Prv, label ='Janela %2d' % (i))

plt.xlabel('Vrv [mL]')
plt.ylabel('Prv [mmHg]')
plt.tight_layout()
plt.legend()
plt.title('Pressão x Volume do ventículo direito')
plt.savefig('pv_loop_right')
plt.show()
    
#Plotando dados Sistema Imune:
#t = y1_imune.t
#V = y1_imune.y[0,:]
#C = y1_imune.y[14,:]
#IgG = y1_imune.y[13,:]
#IgM = y1_imune.y[12,:]

nsize = np.shape(teste)[1]
t = np.linspace(0.0,tf,nsize)
V = teste[0,:]
C = teste[14,:]
IgG = teste[13,:]
IgM = teste[12,:]

dados_im = np.vstack( (t.reshape((1,nsize)), teste) )
np.savetxt("outputs_imune.txt", dados_im)

plt.subplot(2,2,1)
plt.plot(t,np.log10(V+1), color='red', label='V')
plt.xlabel('Tempo [dias]')
plt.ylabel('Viremia [cópias/mL]')
plt.legend()
#plt.ylim(1,1.0e8)
#plt.yscale('log')
plt.grid()

plt.subplot(2,2,2)
plt.plot(t,C, color='blue', label='C')
plt.xlabel('Tempo [dias]')
plt.ylabel('Citocinas [pg/mL]')
plt.legend()
#plt.ylim(0.0,30.0)
plt.grid()

plt.subplot(2,2,3)
plt.plot(t,np.log2(IgG+1), color='orange', label='IgG')
plt.xlabel('Tempo [dias]')
plt.ylabel('IgG [S/CO]')
plt.legend()
#plt.yscale('log', base=2)
#plt.ylim(1,2**7)
plt.grid()

plt.subplot(2,2,4)
plt.plot(t,np.log2(IgM+1), color='black', label='IgM')
plt.xlabel('Tempo [dias]')
plt.ylabel('IgM [S/CO]')
plt.legend()
#plt.yscale('log', base=2)
#plt.ylim(1,2**6)
plt.grid()

plt.tight_layout()
plt.savefig('imune_acoplamento')
plt.show()

# end