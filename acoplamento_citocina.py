import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import odeint
from scipy.integrate import solve_ivp

from resolve_simune_citocina import modelo
from resolve_simune_citocina import resolve_imune
from resolve_cv import resolveCV

if __name__ == "__main__":

  # parametros sistema imune
  pars = {}
  pars['pi_v']     = 1.47
  pars['kv1']      = 9.82e-3
  pars['kv2']      = 6.10e-5
  pars['kv3']      = 6.45e-2
  pars['alpha_ap'] = 1.0
  pars['beta_ap']  = 1.79e-1
  pars['cap1']     = 8.0
  pars['cap2']     = 8.08e6
  pars['gama_apm'] = 4.0e-2
  
  # pars['beta_apm'] = 1.33e-2 #sobreviventes
  pars['beta_apm'] = 1.51e-2 #nao sobreviventes

  # pars['beta_tke'] = 3.5e-6 #sobreviventes  
  pars['beta_tke'] = 1.0e-6 #nao sobreviventes

  pars['alpha_th'] = 2.17e-4
  pars['beta_th']  = 1.8e-5
  pars['pi_th']    = 1.0e-8
  pars['delta_th']  = 3.0e-1
  pars['alpha_tk'] = 1.0
  pars['beta_tk']  = 1.43e-5
  pars['pi_tk']    = 1.0e-8
  #pars['delta_tk']  = 3.0e-1
  pars['delta_tk']  = 3.0e-2
  #pars['alpha_b']  = 3.58e2
  pars['alpha_b']  = 3.578236584
  pars['pi_b1']    = 8.98e-5
  pars['pi_b2']    = 1.27e-8
  pars['beta_ps']  = 6.0e-6
  pars['beta_pl']  = 5.0e-6
  pars['beta_bm']  = 1.0e-6
  pars['delta_ps']  = 2.5
  pars['delta_pl']  = 3.5e-1
  pars['delta_bm']  = 9.75e-4
  pars['pi_bm1']   = 1.0e-5
  pars['pi_bm2']   = 2.5e3
  pars['pi_ps']    = 8.7e-2
  pars['pi_pl']    = 1.0e-3
  pars['delta_am']  = 7.0e-2
  pars['delta_ag']  = 7.0e-2
  pars['pi_capm']  = 3.28e2

  # pars['pi_ci']    = 6.44e-3 #sobreviventes
  pars['pi_ci'] = 9.96e-2 #nao sobreviventes

  pars['pi_ctke']  = 1.78e-2
  pars['gama_c']   = 7.04e2

  # -----------------------------------------------------------------------------

  # condicoes Iniciais sistema imune
  V0   = 61.0  # copies/mL
  Ap0  = 1.0e6 # cells/mL
  ApM0 = 0.0   # cells/mL
  I0   = 0.0   # cells/mL
  ThN0 = 1.0e6 # cells/mL
  ThE0 = 0.0   # cells/mL
  TkN0 = 5.0e5 # cells/mL
  TkE0 = 0.0   # cells/mL
  B0   = 2.5e5 # cells/mL
  Ps0  = 0.0   # cells/mL
  Pl0  = 0.0   # cells/mL
  Bm0  = 0.0   # cells/mL
  IgM0 = 0.0   # S/CO
  IgG0 = 0.0   # S/CO
  C0   = 0.0   # pg/mL

  # adiciona algumas condicoes iniciais nos parametros
  pars['Ap0'] = Ap0
  pars['ThN0'] = ThN0
  pars['TkN0'] = TkN0
  pars['B0'] = B0

  y0_imune = [V0, Ap0, ApM0, I0, ThN0, 
        ThE0, TkN0, TkE0, B0, Ps0, 
        Pl0, Bm0, IgM0, IgG0, C0]
  
  y0cv = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]

  #Tempo total de simulacao do acoplamento:
  tf = 30.0 #dias
  dt = 1.0 #dia 
  N = int(tf/dt)

  #Janela de tempo para resolver o sistema cardiovascular:
  dcv = 5.0 #dias
  tcv = np.arange(0.0, tf+dcv, dcv)
  sol = np.zeros(N)
  t = np.zeros(N)
  
  y1_anteriores = []
  yimune_anteriores = []

  tt = np.array(y0_imune)
  #print(np.shape(tt))
  tt = tt.reshape(15,1)

  teste = np.hstack( ( tt, ) )
  #print(np.shape(teste))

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
    #Sistema Imune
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
    
    #Calcula parametros do covid
    Cmax = 12 #pg/mL
    pCovid['krs'] = 1.0
    pCovid['krp'] = 1.0 + C/Cmax * 1.75 #resistencia pulmonar
    pCovid['kt'] = 1.0 - C/Cmax * 0.25 #frequencia cardiaca
    pCovid['kea'] = 1.0 - C/Cmax * 0.3 #elastancia
    print(' ', pCovid)

    # -------------------------------------------------------------------------
    #Sistema CV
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
  data = np.loadtxt('outputs_%02d.txt' % i)

  Vlv = data[:,8]
  Plv = data[:,16]
  Vrv = data[:,7]
  Prv = data[:,15]

  plt.plot(Vlv, Plv, label ='Janela %2d' % (i+1)) 

plt.xlabel('Vlv [mL]')
plt.ylabel('Plv [mmHg]')
plt.tight_layout()
plt.legend()
plt.show()

for i in range(nc):
  #print(i)
  data = np.loadtxt('outputs_%02d.txt' % i)

  Vlv = data[:,8]
  Plv = data[:,16]
  Vrv = data[:,7]
  Prv = data[:,15]

  plt.plot(Vrv, Prv, label ='Janela %2d' % (i+1)) 

plt.xlabel('Vrv [mL]')
plt.ylabel('Prv [mmHg]')
plt.tight_layout()
plt.legend()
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

plt.subplot(2,2,1)
plt.plot(t,V, color='red', label='V')
plt.xlabel('Time [days]')
plt.ylabel('Viremia [copies/mL]')
plt.legend()
# plt.ylim(1,1e8)
plt.yscale('log')
plt.grid()

plt.subplot(2,2,2)
plt.plot(t,C, color='blue', label='C')
plt.xlabel('Time [days]')
plt.ylabel('Cytokines [pg/mL]')
plt.legend()
# plt.ylim(0,35)
plt.grid()

plt.subplot(2,2,3)
plt.plot(t,IgG, color='orange', label='IgG')
plt.xlabel('Time [days]')
plt.ylabel('IgG [S/CO]')
plt.legend()
plt.yscale('log', base=2)
plt.ylim(1e-3,2**7)
plt.grid()

plt.subplot(2,2,4)
plt.plot(t,IgM, color='black', label='IgM')
plt.xlabel('Time [days]')
plt.ylabel('IgM [S/CO]')
plt.legend()
plt.yscale('log', base=2)
plt.ylim(1e-3,2**6)
plt.grid()

plt.tight_layout()
plt.show()

# end