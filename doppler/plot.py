import matplotlib.pyplot as plt
import pandas as pd

df = pd.read_csv('results/ramped_doppler.csv')
errors = df['OBS_minus_MODEL_Hz']
errors = errors.drop(82)


plt.figure(figsize=(12, 6))
plt.scatter(errors.index, errors.values, s=5, alpha=0.6, color='#1f77b4')
plt.axhline(0, color='black', linestyle='--', linewidth=1)



plt.ylim(-15, 5)

plt.title('Ошибки наблюдений (OBS - MODEL)')
plt.xlabel('Индекс наблюдения')
plt.ylabel('Ошибка (Hz)')
plt.grid(True, which='both', linestyle='--', alpha=0.5)

plt.tight_layout()
plt.savefig('results/ramped_doppler_errors.png', dpi=300)
plt.show()
