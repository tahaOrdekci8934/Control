# Quadrotor Roll Control: PD and PID under Disturbance and Saturation

MATLAB simulation of the roll axis of a quadrotor. It shows why a PD controller leaves an error under a constant disturbance, how the integral term removes it, how large the integral gain can be, and what happens when the motors reach their torque limit.

## Model

Roll dynamics are modelled as a double integrator:

    J * phi_ddot = u - d        G(s) = 1 / (J s^2)

| Symbol | Meaning | Value |
|---|---|---|
| J | Moment of inertia | 0.01 kg m^2 |
| Kp | Proportional gain | 1 Nm/rad |
| Kd | Derivative gain | 0.1 Nm s/rad |
| Ki | Integral gain | 2 Nm/(rad s) |
| d | Disturbance torque, from t = 2 s | 0.1 Nm |

With a zero reference, the transfer function from disturbance to error is

    e/d = G / (1 + C G)

## Results

### 1. Disturbance response

![PD vs PID](figures/PD_vs_PID.png)

At steady state only the P term of the PD controller can balance the disturbance, so the error is d/Kp = 0.1 rad = 5.73 deg. The PID controller returns to 0 deg.

### 2. Torque contribution

![Torque contribution](figures/torque_contribution.png)

The P and D torques go to zero. The integral torque settles at 0.1 Nm and balances the disturbance alone.

### 3. Limit of the integral gain

![Effect of Ki](figures/Ki_stability_limit.png)

The characteristic equation is J s^3 + Kd s^2 + Kp s + Ki = 0. The Routh-Hurwitz criterion gives

    Ki < Kd Kp / J = 10

| Ki | Largest real part of the poles | Result |
|---|---|---|
| 2 | -2.45 | Stable |
| 5 | -1.76 | Stable |
| 9 | -0.26 | Stable, slowly decaying oscillation |
| 11 | +0.24 | Unstable |

### 4. Torque saturation and anti-windup

![Anti-windup](figures/anti_windup.png)

A 45 deg step is applied with the torque limited to 0.1 Nm. Anti-windup is done by clamping: integration is paused while the torque is saturated and the error has the same sign as the commanded torque.

| | No anti-windup | Anti-windup |
|---|---|---|
| Peak angle | 128.0 deg | 58.9 deg |
| Largest integral torque | 1.60 Nm | 0.05 Nm |
| Result after 4 s | Not settled | Settled at 45 deg |

## Assumptions and limitations

- Single axis, linear double integrator. Aerodynamic damping and coupling between axes are neglected.
- Motor and ESC dynamics, time delay and the motor mixer are not modelled.
- The derivative term is ideal. A real implementation needs a low-pass filter.
- The roll angle and roll rate are assumed to be measured without noise.
- Angles above 90 deg in the case without anti-windup show the instability; they are not a prediction of real flight.

## Next steps

- Cascade control: inner roll rate loop and outer angle loop
- Derivative filter and sensor noise
- State-space model and LQR
