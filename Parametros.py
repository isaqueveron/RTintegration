# --- SUBSISTEMA: GERADOR (WEG PMSM) ---
# Parâmetros elétricos e mecânicos do motor/gerador
contante_velocidade = 1.72       # kv [V/(rad/s)]
resistencia_armadura = 0.25      # Ra [Ohm]
indutancia_armadura = 8.5e-3     # La [H]
momento_inercia_gerador = 0.18    # J_ger (Se já estiver incluso no J da turbina, manter 0)
coeficiente_atrito_gerador = 0.015 # b_ger

# --- SUBSISTEMA: TURBINA (AERODINÂMICA) ---
# Parâmetros das pás e da estrutura mecânica
raio_turbina = 3.0               # R [m]
momento_inercia_turbina = 0.18   # J_turb [kg.m²]
coeficiente_atrito_turbina = 0.05 # b_turb
relacao_transmissao = 6       # Gr (Gearbox)

# --- SUBSISTEMA: INVERSOR E CONTROLE ---
# Limites de operação e taxas de variação
torque_maximo_motor = 79.63
slewrate_tensao_armadura = 100.0 # Taxa de variação de Ea [V/s]
velocidade_angular_maxima_beta = 5.0 # Velocidade do Pitch [deg/s]
Tensao_inversor_max = 300        # [V]
Tensao_inversor_min = 0          # [V]

# --- CONSTANTES DE PROJETO / REFERÊNCIA ---
v_nom = 7                      # Velocidade nominal do vento [m/s]
v_minimo = 0                    # Velocidade de cut-in [m/s]
lambda_opt = 7.5                # TSR ideal
w_nom_rpm = 1000                # Rotação nominal [RPM]
Pmec_max = 3000                 # Potência máxima [W]