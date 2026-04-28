import time
import numpy as np
import matplotlib.pyplot as plt

from Parametros import *
from Modelo import TurbinaVirtual
from LCTSfunctions import Torquimeter
from LCINVfunctions import Inverter
from PID import PIDController 

# --- Configuração do Modelo ---
# Instância da Turbina
Minha_Turbina_Virtual = TurbinaVirtual(
    contante_velocidade, resistencia_armadura, indutancia_armadura,
    raio_turbina, momento_inercia_turbina, coeficiente_atrito_turbina,
    slewrate_tensao_armadura, velocidade_angular_maxima_beta, torque_maximo_motor,
    relacao_transmissao, momento_inercia_gerador, coeficiente_atrito_gerador,
    modelo_cp=0
)

# --- Inicialização Serial ---
from inicializacaoserial import selecionar_porta
porta_inversor = selecionar_porta("Inversor")
porta_torquimetro = selecionar_porta("Torquimetro")

Meu_Torquimetro = Torquimeter(Port=porta_torquimetro, Baudrate=230400, Timeout=0.003) 
Meu_Inversor = Inverter(Port=porta_inversor, ADR=1, Baudrate=57600)
Meu_Inversor.ActivateMotor()

# --- Configurações de Controle ---
h = 0.02      # Passo do Modelo (50Hz)
Ts = 0.001    # Passo do PID Hardware (1kHz)
tempo_emulacao = 60

# 1. PID MPPT: Controla a Omega da Turbina Virtual via Ea
pid_w = PIDController(kp=15.0, ki=10.0, kd=0.05, 
                      out_min=Tensao_inversor_min, 
                      out_max=Tensao_inversor_max)

# --- Variáveis de Simulação ---
dados_vento = np.load('vetor_vento_original.npy')
indice_vento = 0
omega_alvo_filtrado = 0

# 2. PID Seguimento: Faz o Motor Real seguir a Omega_gen do Modelo
# out_max deve ser o limite de frequência ou RPM do seu inversor
pid_u = PIDController(kp=1, ki=1.0, kd=0.001, 
                      out_min=0.0, 
                      out_max=1000.0) 

# --- Variáveis de Simulação ---
tau = 0.5 # Ajuste conforme a inércia desejada

# --- Listas para Coleta de Dados ---
tempovec, vento_vec = [], []
absorvida, gerada, entregue = [], [], []
joule, atrito, erro_balanco = [], [], []
rpm_ref_vec, rpm_medido_vec = [], []
u_vec,t_pid_vec = [],[]

start_time = time.perf_counter()
t_modelo = start_time
t_pid = start_time

print("Emulação Iniciada. Rastreando Cp Máximo...")

try:
    while (time.perf_counter() - start_time) < tempo_emulacao:
        Meu_Torquimetro.serialport.reset_input_buffer()
        t_now = time.perf_counter()
        t_decorrido = t_now - start_time

        # =======================================================
        # 1. LOOP DO MODELO (MPPT) - Executa a cada h
        # =======================================================
        if (t_now - t_modelo) >= h:
            v = dados_vento[indice_vento % len(dados_vento)]
            indice_vento += 1
            
            # Cálculo da velocidade alvo para Lambda Ótimo
            # omega = (v * lambda) / R
            omega_alvo = (v * lambda_opt / raio_turbina)
            
            # Filtro para suavizar variações bruscas de vento
            alpha = h / (tau + h)
            omega_alvo_filtrado = alpha * omega_alvo + (1 - alpha) * omega_alvo_filtrado

            # PID calcula a tensão Ea para atingir omega_alvo
            Ea_set = pid_w.compute(
                setpoint = omega_alvo_filtrado,
                measured_value = Minha_Turbina_Virtual.omega,
                dt = h,
                active = (True)
            )

            # Beta travado em 0 para rastreio de máxima potência
            beta_set = 0.0
            
            Minha_Turbina_Virtual.passo(v, Ea_set, beta_set, h)

            # --- ARMAZENAMENTO DE DADOS DO MODELO ---
            tempovec.append(t_decorrido)
            vento_vec.append(v)
            absorvida.append(Minha_Turbina_Virtual.potencia_absorbida_do_vento)
            gerada.append(Minha_Turbina_Virtual.potencia_gerada)
            entregue.append(Minha_Turbina_Virtual.potencia_entregue)
            joule.append(Minha_Turbina_Virtual.perdas_joule)
            atrito.append(Minha_Turbina_Virtual.perdas_atrito)
            erro_balanco.append(Minha_Turbina_Virtual.erro_total_balanco_energetico)

            t_modelo += h

        # =======================================================
        # 2. LOOP DE SINCRONISMO (HARDWARE) - Executa a cada Ts
        # =======================================================
        if (t_now - t_pid) >= Ts:
            omega_gen_ref = Minha_Turbina_Virtual.omega_gen * (60 / (2 * np.pi))
            
            omega_real = Meu_Torquimetro.ReadRaw()[3]
            if omega_real != None:
                pass
            else: omega_real = Meu_Torquimetro.RPM_calibrated

            
            # PID de seguimento de velocidade
            dt = min((t_now - t_pid), 0.1)
            comando_inversor = pid_u.compute(omega_gen_ref, omega_real, dt)
            
            Meu_Inversor.SendReferenceAngularVelocity(comando_inversor)
            
            t_pid_vec.append(t_decorrido)
            u_vec.append(comando_inversor) 
            rpm_ref_vec.append(omega_gen_ref)
            rpm_medido_vec.append(omega_real)
            
            t_pid = t_now

        time.sleep(0.0001) # Alívio de CPU

except KeyboardInterrupt:
    print("Interrompido pelo usuário.")

time.sleep(0.01)
Meu_Inversor.SendReferenceAngularVelocity(0)
time.sleep(0.01)
Meu_Inversor.StopMotor()
print("Motor parado com segurança.")

# -------------------------------------------------------------------------------------------
# ===================== PLOTS (RESTAURADOS) =================================================
# -------------------------------------------------------------------------------------------

# Ajuste de tamanho das listas (caso o loop de hardware tenha mais pontos que o modelo)
min_len = min(len(tempovec), len(rpm_medido_vec))

plt.figure()
plt.title('Balanço de Potências (W)\n Turbina Virtual')
plt.plot(tempovec[:min_len], absorvida[:min_len], label='P. Absorvida do Vento (Total)', color='blue')
plt.plot(tempovec[:min_len], gerada[:min_len], label='P. Gerada (Total)', color='lightblue')
plt.plot(tempovec[:min_len], entregue[:min_len], label='P. Entregue (Líquida)', color='green', linewidth=2)
plt.plot(tempovec[:min_len], joule[:min_len], label='Perdas Elétricas (Ra)', color='red', linestyle='--')
plt.plot(tempovec[:min_len], atrito[:min_len], label='Perdas Mecanica (b)', color='orange', linestyle='-')
plt.axhline(y=Pmec_max, color='yellow', linestyle='--', label='P. Gerada Max')
plt.ylabel('Watts [W]')
plt.legend(loc='upper right', fontsize='small', ncol=2)
plt.grid(True)

plt.figure()
plt.subplot(2, 1, 1)
plt.plot(t_pid_vec, rpm_medido_vec, label='RPM Medido no eixo fisico', color='black')
plt.plot(t_pid_vec, rpm_ref_vec, label='RPM Referência dado pelo modelo', color='red', linestyle='--')
plt.title('Controle de Velocidade (Seguimento de Hardware)')
plt.ylabel('Rotações por minuto [RPM]')
plt.legend()
plt.grid(True)

plt.subplot(2, 1, 2)
u_min = 0
u_max = 1000
if u_max - u_min == 0:
    u_norm = np.zeros_like(u_vec)
else:
    u_norm = 100 * (u_vec - u_min) / (u_max - u_min)
plt.plot(t_pid_vec, u_norm, label='u sinal de controle (norm)', color='blue')
plt.ylabel('% (0-100)')
plt.title('Esforço de controle (Normalizado)')
plt.grid(True)
plt.legend()

plt.figure()
plt.plot(tempovec[:min_len], vento_vec[:min_len])
plt.title('vento (Modelo Virtual)')
plt.xlabel('Tempo [s]')
plt.grid(True)
plt.show()
