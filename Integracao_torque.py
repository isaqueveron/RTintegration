import time
import numpy as np
import matplotlib.pyplot as plt

# --- Importações de Módulos Locais ---
from Parametros import *
from Modelo import TurbinaVirtual
from LCTSfunctions import Torquimeter
from LCINVfunctions import Inverter
from PID import PIDController 

# --- 1. Configuração do Modelo da Turbina ---
Minha_Turbina_Virtual = TurbinaVirtual(
    contante_velocidade, resistencia_armadura, indutancia_armadura,
    raio_turbina, momento_inercia_turbina, coeficiente_atrito_turbina,
    slewrate_tensao_armadura, velocidade_angular_maxima_beta, torque_maximo_motor,
    relacao_transmissao, momento_inercia_gerador, coeficiente_atrito_gerador,
    modelo_cp=0
)

# --- 2. Inicialização de Hardware ---
from inicializacaoserial import selecionar_porta
porta_inversor = selecionar_porta("Inversor")
porta_torquimetro = selecionar_porta("Torquimetro")

Meu_Torquimetro = Torquimeter(Port=porta_torquimetro, Baudrate=230400, Timeout=0.003) 
Meu_Inversor = Inverter(Port=porta_inversor, ADR=1, Baudrate=57600)
Meu_Inversor.ActivateMotor()

# --- 3. Parâmetros de Controle e Simulação ---
h = 0.02      # Passo do Modelo (50Hz)
Ts = 0.001    # Passo do Hardware (1kHz)
tempo_emulacao = 60
t_update_grafico = 0.5 # Taxa de atualização do visor/gráficos (2Hz)

# PID MPPT (Velocidade da Turbina)
pid_w = PIDController(kp=15.0, ki=10.0, kd=0.05, 
                      out_min=Tensao_inversor_min, 
                      out_max=Tensao_inversor_max)

# PID Seguimento (Torque no Motor Real)
pid_u = PIDController(kp=400, ki=200, kd=0.0, 
                      out_min=0.0, 
                      out_max=1000.0) 

# --- 4. Preparação de Dados e Listas ---
dados_vento = np.load('vetor_vento.npy')
v = 0
indice_vento = 0
tau_filtro_omega_alvo_virtual = 0.5
tau_filtro_sensor_torque = 0.05
pot_filtrada = 0
torque_filtrado = 0
omega_alvo_filtrado = 0

# Listas de armazenamento
tempovec,tensao_armadura,corrente,potencia_entregue,hss_vec,cp_vec = [],[],[],[],[],[]
t_pid_vec, u_vec, torque_ref_vec, torque_medido_vec, latencia_vec, pot_medida_vec = [],[],[],[],[],[]
omega_gen_vec, omega_real_gerador = [],[]

# --- 5. Interface Gráfica em Tempo Real (RT) ---
plt.ion() 
fig_rt, (ax_torque, ax_pot) = plt.subplots(2, 1, figsize=(10, 8))
fig_rt.canvas.manager.set_window_title('Monitoramento em Tempo Real - Bancada de Emulação')

# Subplot de Torque
line_torque_ref, = ax_torque.plot([], [], 'r--', label='Torque Ref (Modelo)')
line_torque_real, = ax_torque.plot([], [], 'k-', label='Torque Real (Eixo)')
ax_torque.set_ylabel("Torque [N.m]")
ax_torque.legend(loc='upper right')
ax_torque.grid(True)

# Subplot de Potência
line_pot_virt, = ax_pot.plot([], [], 'purple', label='Potência Eixo Virtual')
line_pot_real, = ax_pot.plot([], [], 'black', linestyle=':', label='Potência Eixo Real')
ax_pot.set_xlabel("Tempo [s]")
ax_pot.set_ylabel("Potência [W]")
ax_pot.legend(loc='upper right')
ax_pot.grid(True)

# Visor Digital de Potência
visor_potencia = ax_pot.text(0.5, 0.85, '', transform=ax_pot.transAxes, 
                             fontsize=16, fontweight='bold', color='darkgreen',
                             ha='center', bbox=dict(facecolor='white', alpha=0.8, edgecolor='green'))

plt.tight_layout()

# --- 6. Loop de Execução Principal ---
start_time = time.perf_counter()
t_modelo = start_time
t_pid = start_time
t_last_plot = start_time

print(f"Emulação Iniciada por {tempo_emulacao}s...")

try:
    while (time.perf_counter() - start_time) < tempo_emulacao:
        t_now = time.perf_counter()
        t_decorrido = t_now - start_time

        # --- LOOP DO MODELO (50Hz) ---
        if (t_now - t_modelo) >= h:                     
            v = dados_vento[indice_vento % len(dados_vento)]
            indice_vento += 1
            
            # Cálculo de MPPT (Lambda Ótimo)
            omega_alvo = (v * lambda_opt / raio_turbina)
            alpha = h / (tau_filtro_omega_alvo_virtual + h)
            omega_alvo_filtrado = alpha * omega_alvo + (1 - alpha) * omega_alvo_filtrado
            
            Ea_set = pid_w.compute(omega_alvo_filtrado, Minha_Turbina_Virtual.omega, h, True)

            Minha_Turbina_Virtual.omega_gen = Meu_Torquimetro.RPM_calibrated/(60 / (2 * np.pi))
            Minha_Turbina_Virtual.omega = Minha_Turbina_Virtual.omega_gen / relacao_transmissao
    
            Minha_Turbina_Virtual.passo(v, Ea_set, 0.0, h)

            # Armazenamento Modelo
            tempovec.append(t_decorrido)
            tensao_armadura.append(Minha_Turbina_Virtual.Ea)
            corrente.append(Minha_Turbina_Virtual.ia)
            potencia_entregue.append(Minha_Turbina_Virtual.potencia_entregue)
            hss_vec.append(Minha_Turbina_Virtual.potencia_hss)
            cp_vec.append(Minha_Turbina_Virtual.cp)
            
            t_modelo += h

        # --- LOOP DE HARDWARE (1000Hz) ---
        if (t_now - t_pid) >= Ts:
            t_comm_start = time.perf_counter()
            Meu_Torquimetro.ReadRaw() # Leitura do sensor físico
            torque_real = Meu_Torquimetro.Torque_calibrated 
            potencia_real = Meu_Torquimetro.Potencia_calculated
            velo_ang_real = Meu_Torquimetro.RPM_calibrated * (2 * np.pi)/60
            
            # Referência de torque vinda das pás para o eixo do gerador
            torque_aero_ref = Minha_Turbina_Virtual.torque_aerodinamico_pas / relacao_transmissao
            
            # Filtragem de sinais ruidosos
            alpha_tq = Ts / (tau_filtro_sensor_torque + Ts)
            pot_filtrada = alpha_tq * potencia_real + (1 - alpha_tq) * pot_filtrada
            torque_filtrado = alpha_tq * torque_real + (1 - alpha_tq) * torque_filtrado

            # Controle de seguimento
            comando_inversor = pid_u.compute(torque_aero_ref, torque_filtrado, Ts)
            
            if Meu_Torquimetro.Potencia_calculated < Pmec_max:
                Meu_Inversor.SendReferenceAngularVelocity(comando_inversor)
            else:
                print("Limite de potência atingido!")
                break
                
            # Armazenamento Hardware
            t_pid_vec.append(t_decorrido)
            u_vec.append(comando_inversor) 
            torque_ref_vec.append(torque_aero_ref)
            torque_medido_vec.append(torque_filtrado)
            pot_medida_vec.append(pot_filtrada)
            latencia_vec.append((time.perf_counter() - t_comm_start) * 1000)

            omega_gen_vec.append(Minha_Turbina_Virtual.omega_gen * 60 / (2 * np.pi))
            omega_real_gerador.append(Meu_Torquimetro.RPM_calibrated)

            
            t_pid = t_now

        # --- ATUALIZAÇÃO DA INTERFACE (RT) ---
        if (t_now - t_last_plot) >= t_update_grafico:
            line_torque_ref.set_data(t_pid_vec, torque_ref_vec)
            line_torque_real.set_data(t_pid_vec, torque_medido_vec)
            line_pot_virt.set_data(tempovec, hss_vec)
            line_pot_real.set_data(t_pid_vec, pot_medida_vec)
            
            if len(pot_medida_vec) > 0:
                visor_potencia.set_text(f'POTÊNCIA NO EIXO: {pot_medida_vec[-1]:.2f} W')
            
            for ax in [ax_torque, ax_pot]:
                ax.relim()
                ax.autoscale_view()
            
            plt.pause(0.001)
            t_last_plot = t_now

        time.sleep(0.0001) # Redução de carga da CPU

finally:
    # Desligamento Seguro
    Meu_Inversor.SendReferenceAngularVelocity(0)
    time.sleep(0.1)
    Meu_Inversor.StopMotor()
    plt.ioff()
    print("Motor parado. Gerando gráficos de análise final...")

    # --- 7. Gráficos de Análise Pós-Emulação ---

    # Figura 1: Balanço de Potências do Modelo
    plt.figure("Modelo Virtual Gerador")
    #plt.plot(tempovec, potencia_entregue, label='P. Entregue (Líquida) [W]', linewidth=2)
    #plt.plot(tempovec, corrente, '--', label='Corrente virtual [A]')
    #plt.plot(tempovec, tensao_armadura, '--', label='Tensao virtual [V]')
    plt.plot(tempovec, cp_vec, '--', label='Coeficiente Potencia [V]')
    plt.legend(ncol=2); plt.grid(True)

    # Figura 2: Desempenho do Controle de Torque
    plt.figure("Seguimento de Hardware")
    plt.subplot(2, 1, 1)
    plt.plot(t_pid_vec, torque_medido_vec, 'k', label='Torque Real')
    plt.plot(t_pid_vec, torque_ref_vec, 'r--', label='Torque Ref')
    plt.ylabel('N.m'); plt.legend(); plt.grid(True)
    plt.subplot(2, 1, 2)
    plt.plot(t_pid_vec, u_vec, 'b', label='Esforço Control (u)')
    plt.ylabel('Ref Inversor'); plt.legend(); plt.grid(True)

    # Figura 3: Latência e Erro
    fig, ax1 = plt.subplots()
    plt.plot(t_pid_vec, latencia_vec, color='teal', alpha=0.5, label='Latência')
    plt.ylabel('Latência [ms]')
    plt.grid(True)

    # Figura 4: Comparação Final Virtual vs Real
    plt.figure("Validação Final")
    plt.plot(tempovec, hss_vec, 'purple', label='Potência Modelo (Ref)')
    plt.plot(t_pid_vec, pot_medida_vec, 'k--', alpha=0.7, label='Potência Real (Medida no Eixo)')
    plt.title('Comparação de Potência: Modelo vs Realidade')
    plt.ylabel('Watts [W]'); plt.legend(); plt.grid(True)

    plt.figure("Validação veocidade angular")
    plt.plot(t_pid_vec, omega_gen_vec, 'purple', label='Velocidade Modelo (Ref)')
    plt.plot(t_pid_vec, omega_real_gerador, 'k--', alpha=0.7, label='Velocidade Real (Medida)')
    plt.title('Comparação de Velocidade Angular: Modelo vs Realidade')
    plt.ylabel('[RPM]'); plt.legend(); plt.grid(True)

    plt.show()