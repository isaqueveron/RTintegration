import numpy as np

class TurbinaVirtual:    
    def __init__(self,
                 contante_velocidade,
                 resistencia_armadura,
                 indutancia_armadura,
                 raio_turbina,
                 momento_inercia_turbina,
                 coeficiente_atrito_turbina,
                 slewrate_tensao_armadura,
                 velocidade_angular_maxima_beta,
                 torque_maximo_motor,
                 relacao_transmissao = 1.0,
                 momento_inercia_gerador = 0.0,
                 coeficiente_atrito_gerador = 0.0,
                 corrente_aramdura_inicial = 0.0,
                 velo_angular_turbina_inicial = 0.0,
                 modelo_cp = 0):

        self.modelo_cp = modelo_cp

        self.torque_maximo_motor = torque_maximo_motor
        self.kv  = contante_velocidade
        self.Ra  = resistencia_armadura
        self.La  = indutancia_armadura
        self.Gr  = relacao_transmissao
        self.rho = 1.2754 
        self.R   = raio_turbina
        self.A   = np.pi*raio_turbina**2
        self.J   = momento_inercia_turbina+momento_inercia_gerador*relacao_transmissao**2

        self.inv_La = 1/self.La
        self.inv_J = 1/self.J

        self.b_turb         = coeficiente_atrito_turbina
        self.b_ger          = coeficiente_atrito_gerador
        self.b_equivalente  = self.b_turb + (self.b_ger * (self.Gr**2))

        self.slewrate_Ea    = slewrate_tensao_armadura
        self.taxa_beta      = np.deg2rad(velocidade_angular_maxima_beta)        

        #valores atuais
        self.ia         = corrente_aramdura_inicial
        self.omega      = velo_angular_turbina_inicial
        self.cp         = 0
        self.beta       = 0
        self.Ea         = 0
        self.omega_gen  = 0
        
        # Torques
        self.torque_eletromagnetico_gen = 0 
        self.torque_aerodinamico_pas = 0
        self.torque_atrito_pas = 0
        self.torque_atrito_gen = 0
        self.torque_resultante_lss = 0
        self.torque_resultante_hss = 0
        self.torque_load_reflected = 0

        # Potências
        self.perdas_joule = 0
        self.perdas_atrito = 0
        self.potencia_absorbida_do_vento = 0
        self.potencia_hss = 0
        self.potencia_gerada = 0
        self.potencia_inercial = 0
        self.potencia_entregue = 0
        self.erro_total_balanco_energetico  = 0

        #valores anteriores
        self.beta_ultimo  = 0
        self.Ea_ultimo    = 0


    def calcular_cp(self, lamb, beta):
        if self.modelo_cp == 0:
            beta_deg = np.rad2deg(beta)
            c1, c2, c3, c5, c6 = 0.5, 116, 0.4, 5, 21
            termo_1 = 1.0 / (lamb + 0.08 * beta_deg) if (lamb + 0.08 * beta_deg) != 0 else 0
            termo_2 = 0.035 / (beta_deg**3 + 1.0)
            li_inv = termo_1 - termo_2
            cp = c1 * (c2 * li_inv - c3 * beta_deg - c5) * np.exp(-c6 * li_inv)
        if self.modelo_cp == 1:
            cp = ((0.44 - 0.167 * beta) * np.sin(((np.pi * lamb) / 15 - 0.3 * beta))) - 0.16 * lamb * beta
        return max(0, cp)

    def calcular_torque_aerodinamico(self, v, omega_turb, beta):
        if v <= 0.1: return 0
        elif omega_turb <= 1: return self.torque_maximo_motor * self.Gr
        
        lamb = (self.R * omega_turb) / v
        self.cp = self.calcular_cp(lamb, beta)
    
        Tm = (0.5 * self.rho * self.A * (v**3) * self.cp) / omega_turb
        return min(Tm,self.torque_maximo_motor * self.Gr)
        
    def f1_dia_dt(self, ia, omega_turb, Ea):
        # Usando inv_La pré-calculado
        return self.inv_La * (self.kv * (omega_turb * self.Gr) - self.Ra * ia - Ea)

    def f2_domega_dt(self, ia, omega_turb, Tm):
        Te_ref = (self.kv * ia) * self.Gr
        aceleracao_turbina_teorica = self.inv_J * (Tm - Te_ref - (self.b_equivalente * omega_turb))
        
        # Se o limite de 100 RPM/s for para o EIXO DO GERADOR (HSS):
        limite_gerador_rad_s2 = 100 * (2 * np.pi / 60) 
        limite_turbina_rad_s2 = limite_gerador_rad_s2 / self.Gr

        #return aceleracao_turbina_teorica
        return np.clip(aceleracao_turbina_teorica, -limite_turbina_rad_s2, limite_turbina_rad_s2)

    def passo(self, vento, Ea_setpoint, beta_setpoint, passo_rk4):
        h = passo_rk4

        # 1. Slew Rate (Limitação de rampa física)
        self.Ea = self.Ea_ultimo + np.clip(Ea_setpoint - self.Ea_ultimo, -self.slewrate_Ea * h, self.slewrate_Ea * h)
        self.Ea_ultimo = self.Ea

        self.beta = self.beta_ultimo + np.clip(beta_setpoint - self.beta_ultimo, -self.taxa_beta * h, self.taxa_beta * h)
        self.beta_ultimo = self.beta

        # 2. Torque Aero
        Tm = self.calcular_torque_aerodinamico(vento, self.omega, self.beta)

        # 3. RK4
        # K1
        k1_ia = h * self.f1_dia_dt(self.ia, self.omega, self.Ea)
        k1_om = h * self.f2_domega_dt(self.ia, self.omega, Tm)
        # K2
        k2_ia = h * self.f1_dia_dt(self.ia + 0.5*k1_ia, self.omega + 0.5*k1_om, self.Ea)
        k2_om = h * self.f2_domega_dt(self.ia + 0.5*k1_ia, self.omega + 0.5*k1_om, Tm)
        # K3
        k3_ia = h * self.f1_dia_dt(self.ia + 0.5*k2_ia, self.omega + 0.5*k2_om, self.Ea)
        k3_om = h * self.f2_domega_dt(self.ia + 0.5*k2_ia, self.omega + 0.5*k2_om, Tm)
        # K4
        k4_ia = h * self.f1_dia_dt(self.ia + k3_ia, self.omega + k3_om, self.Ea)
        k4_om = h * self.f2_domega_dt(self.ia + k3_ia, self.omega + k3_om, Tm)

        # Atualização dos Estados
        self.ia += (k1_ia + 2*k2_ia + 2*k3_ia + k4_ia) / 6.0
        self.ia = max(0,self.ia)
        self.omega += (k1_om + 2*k2_om + 2*k3_om + k4_om) / 6.0
        self.omega = max(0,self.omega)

        self.omega_gen = self.omega * self.Gr

        # Torques
        self.torque_aerodinamico_pas = Tm
        self.torque_eletromagnetico_gen = self.kv * self.ia

        self.torque_atrito_pas = self.b_turb * self.omega
        self.torque_atrito_gen = self.b_ger * self.omega_gen

        self.torque_load_reflected = self.torque_eletromagnetico_gen * self.Gr
        

        # Potências
        self.perdas_joule = self.Ra * self.ia**2
        self.perdas_atrito_pas = (self.torque_atrito_pas * self.omega)
        self.perdas_atrito_gen = (self.torque_atrito_gen * self.omega_gen)        
        
        self.potencia_absorbida_do_vento = self.torque_aerodinamico_pas * self.omega
        self.potencia_hss = self.potencia_absorbida_do_vento - self.perdas_atrito_pas
        self.potencia_gerada = self.torque_eletromagnetico_gen * self.omega_gen # absorvida - perdas por atrito
        
        torque_aceleracao = (self.torque_aerodinamico_pas - 
                             self.torque_atrito_pas - 
                             (self.torque_atrito_gen * self.Gr) - 
                             self.torque_load_reflected)
        
        self.potencia_inercial = torque_aceleracao * self.omega
        
        self.potencia_entregue = (self.potencia_gerada - self.perdas_joule) # gerada - perdas ef. joule


        
        
        # 3. Balanço Energético
        self.erro_total_balanco_energetico = self.potencia_absorbida_do_vento - (
                                            self.perdas_atrito_pas +
                                            self.perdas_atrito_gen + 
                                            self.potencia_gerada + 
                                            self.potencia_inercial)
        return ()