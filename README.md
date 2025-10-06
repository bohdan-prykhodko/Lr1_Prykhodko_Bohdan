# Lr1_Prykhodko_Bohdan
## Тема: Чисельне моделювання процесів за допомогою математичних моделей типу „хижак-жертва”
## Мета роботи
<ul>
<li>Моделювання взаємодії «хижак–жертва» за системою Лотки–Вольтерри;</li>
<li>Чисельне розв’язання методом Рунге–Кутта 4-го порядку;</li>
<li>Побудова часових рядів і фазового портрета; аналіз динаміки.</li>
</ul>

# Постановка задачі 
Потрібно реалізувати чисельну симуляцію двовимірної нелінійної системи Лотки–Вольтерри, що описує зміну чисельностей популяцій жертв X і хижаків Y.
На основі заданих параметрів процесів взаємодії (a,b), природного росту та смертності (g,s), а також початкових умов (X0,Y0), необхідно:
<ul>
<li>виконати інтегрування на відрізку часу [0,tmax] з кроком Δt методом Рунге–Кутта 4-го порядку;</li>
<li>візуалізувати часові ряди та фазову траєкторію;</li>
<li>інтерпретувати отримані результати.</li>
</ul>

# Вхідні дані 
Варіант 5
<ul>
  <li>(a = 0.01)</li>
  <li>(b = 0.001)</li>
  <li>(g = 0.2)</li>
  <li>(s = 0.3)</li>
  <li>(X(0) = 100), (Y(0) = 40)</li>
</ul>

Варіант 6
<ul>
  <li>(a = 0.02)</li>
  <li>(b = 0.002)</li>
  <li>(g = 0.1)</li>
  <li>(s = 0.2)</li>
  <li>(X(0) = 100), (Y(0) = 40)</li>
</ul>

# Програмна реалізація 

    import numpy as np
    import matplotlib.pyplot as plt

      def lotka_volterra(a, b, g, s, X0, Y0, t_max, dt):
          def dX_dt(X, Y): return g*X - a*X*Y          
          def dY_dt(X, Y): return -s*Y + b*X*Y         

          t = np.arange(0, t_max + dt, dt)
          X, Y = np.zeros_like(t), np.zeros_like(t)
          X[0], Y[0] = X0, Y0

          for i in range(len(t) - 1):
              k1x, k1y = dX_dt(X[i], Y[i]), dY_dt(X[i], Y[i])
              k2x, k2y = dX_dt(X[i] + dt*k1x/2, Y[i] + dt*k1y/2), dY_dt(X[i] + dt*k1x/2, Y[i] + dt*k1y/2)
              k3x, k3y = dX_dt(X[i] + dt*k2x/2, Y[i] + dt*k2y/2), dY_dt(X[i] + dt*k2x/2, Y[i] + dt*k2y/2)
              k4x, k4y = dX_dt(X[i] + dt*k3x,   Y[i] + dt*k3y),   dY_dt(X[i] + dt*k3x,   Y[i] + dt*k3y)
              X[i+1] = X[i] + dt*(k1x + 2*k2x + 2*k3x + k4x)/6
              Y[i+1] = Y[i] + dt*(k1y + 2*k2y + 2*k3y + k4y)/6

        return t, X, Y

    #variant 5
    t, X, Y = lotka_volterra(a=0.01, b=0.001, g=0.2, s=0.3, X0=100, Y0=40, t_max=200, dt=0.1)

    #vartiant 6
    t, X, Y = lotka_volterra(a=0.02, b=0.002, g=0.1, s=0.2, X0=100, Y0=40, t_max=200, dt=0.1)
## Графіки

    #Ілюстрація динаміки зміни розміру популяцій хижаків та жертв
    plt.figure(figsize=(8, 5))
    plt.plot(t, X, label="Жертви")
    plt.plot(t, Y, label="Хижаки")
    plt.title("Варіант 5")
    plt.xlabel("Час")
    plt.ylabel("Популяція")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()

    #Побудова фазового простору
    plt.figure(figsize=(7, 6))
    plt.plot(X, Y)
    plt.title("Фазовий портрет (Варіант 5)")
    plt.xlabel("Жертви")
    plt.ylabel("Хижаки")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
<img width="795" height="498" alt="image" src="https://github.com/user-attachments/assets/90f49b5f-ecf7-4c2c-9e59-325a7766bcb6" />
<img width="700" height="596" alt="image" src="https://github.com/user-attachments/assets/44e027ad-ba7f-4c41-90a3-e4f2de006a36" />
<img width="797" height="496" alt="image" src="https://github.com/user-attachments/assets/4e60fe8b-2f60-43dd-8ff4-bdf1e2a32f08" />
<img width="699" height="596" alt="image" src="https://github.com/user-attachments/assets/3993e8de-3e63-4411-bcbd-26fb0f8bf142" />




  
