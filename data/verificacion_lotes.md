# Verificación exacta del caso p = 11 (sin hash)

Programa: `verificar.cpp` (escrito por GPT/Codex). Lo ejecutó Claude con `correr.sh`: 16 procesos y 4096 lotes (`lotes/lote_*.txt`). Los parámetros fueron N = 600, E = 80, τ = 60, split = 7.

Control: con N = 7 salen 112 801 hojas, igual que la suma de `d40_*.txt` en n = 7.

## Totales (con u_0 = 1; multiplicar por 10 para todas las palabras)
- Nodos visitados: 178 623 179 279. Tiempo total de CPU: 15 690 s (unos 17 min de reloj).
- Hojas (palabras NV de longitud 600): 8 606 670, es decir, 86 066 700 en total.
- Prefijos distintos de longitud 520: 6 148 796, es decir, 61 487 960 en total. Todos se pueden extender a una palabra de longitud 601.
- Fallos de Berlekamp–Massey (2·LC ≥ 460): ninguno. La complejidad lineal máxima es 25.
- La recurrencia mínima es invertible (último coeficiente ≠ 0) en todos los casos.
- Recorriendo hacia atrás dentro de [0, 520), la recurrencia mínima de la ventana [60, 520) se cumple ya desde la posición 11 como muy tarde (preperíodo máximo 11).

Los histogramas de LC coinciden exactamente, multiplicados por 10, con los de `periodicidad/fwlc.c`, que usaba hash: 370, 4410, …, 2200.

## Conclusión
Toda sucesión NV sobre F_11 cumple una recurrencia lineal invertible de orden ≤ 25. Por tanto es periódica a partir de la posición 11 como muy tarde, y hay a lo sumo 61 487 960 sucesiones.

La comprobación es exacta: compara prefijos completos, sin hash. La han hecho dos programas independientes que dan los mismos números.
