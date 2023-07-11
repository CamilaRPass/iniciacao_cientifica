#Importando bibliotecas
import numpy as np 
import math
import matplotlib.pyplot as plt

def plot_imune(arq):

    # tratamento dos dados
    dados_im = np.loadtxt(arq)
    t = dados_im[0,:]
    V = dados_im[1,:]
    C = dados_im[15,:]
    IgG = dados_im[14,:]
    IgM = dados_im[13,:]

    # plots
    plt.subplot(2,2,1)
    plt.plot(t,np.log10(V+1), color='red', label='V')
    plt.xlabel('Tempo [dias]')
    plt.ylabel('Viremia $\\log_{10}$[cópias/mL]')
    plt.legend()
    plt.grid()

    plt.subplot(2,2,2)
    plt.plot(t,C, color='blue', label='C')
    plt.xlabel('Tempo [dias]')
    plt.ylabel('Citocinas [pg/mL]')
    plt.legend()
    plt.grid()

    plt.subplot(2,2,3)
    plt.plot(t,np.log2(IgG+1), color='orange', label='IgG')
    plt.xlabel('Tempo [dias]')
    plt.ylabel('IgG $\\log_{2}$[S/CO]')
    plt.legend()
    plt.grid()

    plt.subplot(2,2,4)
    plt.plot(t,np.log2(IgM+1), color='black', label='IgM')
    plt.xlabel('Tempo [dias]')
    plt.ylabel('IgM $\\log_{2}$[S/CO]')
    plt.legend()
    plt.grid()

    plt.tight_layout()
    plt.savefig('outputs_imune/imune_acoplamento')
    plt.show()

if __name__ == "__main__":

    arq = "outputs_imune/outputs_imune.txt"
    plot_imune(arq)

