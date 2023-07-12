#Importando bibliotecas
import numpy as np 
import math
import matplotlib.pyplot as plt

def plot_cv(tf, dcv, path):
    
    # Sistema Cardiovascular
    nc = int(tf / dcv)
    for i in range(nc+1):
    
        data = np.loadtxt(path + '/' + 'outputs_cv_%02d.txt' % i)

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
    plt.title('Pressão x Volume do ventrículo esquerdo')
    plt.savefig(path + '/' + 'Plv_Vlv.png')
    plt.show()

    for i in range(nc+1):
    
        data = np.loadtxt(path + '/' + 'outputs_cv_%02d.txt' % i)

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
    plt.title('Pressão x Volume do ventrículo direito')
    plt.savefig(path + '/' + 'Prv_Vrv.png')
    plt.show()

if __name__ == "__main__":

    # -------------------------------------------------------------------------

    tf = 120.0 #dias
    dcv = 5.0 #dias

    # -------------------------------------------------------------------------
    sid = 123
    path = 'outputs_cv_%04d' % sid

    plot_cv(tf, dcv, path)

    