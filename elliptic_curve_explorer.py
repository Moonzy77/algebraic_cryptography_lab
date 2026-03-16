import math
import random


def euclid_algorithm(a, b):
    """Расширенный алгоритм Евклида"""
    x2, x1 = 1, 0
    y2, y1 = 0, 1
    
    while b > 0:
        q = a // b
        r = a - q * b
        x = x2 - q * x1
        y = y2 - q * y1
        
        a, b = b, r
        x2, x1 = x1, x
        y2, y1 = y1, y
    
    return a, x2, y2

def mod_inverse(a, p):
    """Нахождение обратного элемента по модулю p"""
    if a == 0:
        return None
    d, x, y = euclid_algorithm(a, p)
    if d != 1:
        return None
    return x % p

def legendre(a, p):
    """Символ Лежандра"""
    ls = pow(a, (p-1)//2, p)
    return -1 if ls == p-1 else ls

def prime_number(n):
    """Проверка числа на простоту"""
    if n <= 1:
        return False
    if n <= 3:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    
    for _ in range(10):
        a = random.randint(2, n-2)
        if pow(a, n-1, n) != 1:
            return False
    return True

def not_singular(a, b, p):
    """Проверка несингулярности кривой"""
    discriminant = (-4 * pow(a, 3, p) - 27 * pow(b, 2, p)) % p
    return discriminant != 0

def format_equation(a, b, p):
    """Форматирование уравнения кривой"""
    a_mod = a % p
    b_mod = b % p
    
    if a_mod == 0 and b_mod == 0:
        return f"y² = x³ (mod {p})"
    elif a_mod == 0:
        if b_mod < 0:
            return f"y² = x³ - {abs(b_mod)} (mod {p})"
        else:
            return f"y² = x³ + {b_mod} (mod {p})"
    elif b_mod == 0:
        if a_mod < 0:
            return f"y² = x³ - {abs(a_mod)}x (mod {p})"
        else:
            return f"y² = x³ + {a_mod}x (mod {p})"
    else:
        a_str = f" - {abs(a_mod)}" if a_mod < 0 else f" + {a_mod}"
        b_str = f" - {abs(b_mod)}" if b_mod < 0 else f" + {b_mod}"
        return f"y² = x³{a_str}x{b_str} (mod {p})"

def format_point(point, p):
    """Форматирование точки для вывода"""
    if point is None:
        return "O"
    
    x, y = point
    
    if x > p//2:
        x_display = x - p
    else:
        x_display = x
    
    if y > p//2:
        y_display = y - p
    else:
        y_display = y
    
    return f"({x_display},{y_display})"

def find_divisors(n):
    """Нахождение всех делителей числа"""
    if n <= 0:
        return []
    
    divisors = []
    limit = int(math.sqrt(n))
    
    for i in range(1, limit + 1):
        if n % i == 0:
            divisors.append(i)
            if i != n // i:
                divisors.append(n // i)
    
    return sorted(divisors)


#операции
def point_addition(P, Q, a, p):
    """Сложение точек на эллиптической кривой"""
    if P is None:
        return Q
    if Q is None:
        return P
    
    x1, y1 = P
    x2, y2 = Q
    
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    
    if x1 != x2:
        lam = ((y2 - y1) * mod_inverse(x2 - x1, p)) % p
    else:
        if y1 == 0:
            return None
        lam = ((3 * x1 * x1 + a) * mod_inverse(2 * y1, p)) % p
    
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    
    return (x3, y3)

def scalar_multiply(P, k, a, p):
    """Умножение точки на скаляр"""
    if k == 0 or P is None:
        return None
    
    result = None
    current = P
    
    while k > 0:
        if k & 1:
            result = point_addition(result, current, a, p)
        current = point_addition(current, current, a, p)
        k >>= 1
    
    return result

def point_curve(P, a, b, p):
    """Проверка, лежит ли точка на кривой"""
    if P is None:
        return True
    x, y = P
    left = (y * y) % p
    right = (pow(x, 3, p) + a * x + b) % p
    return left == right

def point_negation(P, p):
    """Нахождение противоположной точки"""
    if P is None:
        return None
    x, y = P
    return (x, (-y) % p)



def compute_all_points_naitive(a, b, p):
    """Наивный алгоритм подсчета точек"""
    points = []
    
    for x in range(p):
        rhs = (pow(x, 3, p) + a * x + b) % p
        ls = legendre(rhs, p)
        
        if ls == 1:
            # Находим первый y
            y_found = None
            for y in range(p):
                if (y * y) % p == rhs:
                    y_found = y
                    break
            
            if y_found is not None:
                points.append((x, y_found))
                neg_y = (-y_found) % p
                if neg_y != y_found:
                    points.append((x, neg_y))
        elif ls == 0:
            points.append((x, 0))
    
    points.append(None)  # Бесконечно удаленная точка
    return points

def get_point(P, a, p, max_check=None):
    """алгоритм определения порядка точки (для малых p)"""
    if P is None:
        return 1
    
    if max_check is None:
        max_check = p * 3
    
    current = P
    for n in range(1, max_check + 1):
        if current is None:
            return n
        current = point_addition(current, P, a, p)
    
    return None


#алгоритм подсчета порядка группы
def count_points_curve(a, b, p):
    """Считает порядок группы точек эллиптической кривой"""
    count = 0  # число точек (без точки на бесконечности)

    for x in range(p):
        # Вычисляем f(x) = x³ + a*x + b mod p
        f_x = (pow(x, 3, p) + a * x + b) % p

        if f_x == 0:
            # Одна точка: (x, 0)
            count += 1
        elif legendre(f_x, p) == 1:
            # Два решения: (x, y) и (x, -y)
            count += 2

    # Добавляем точку на бесконечности
    return count + 1


#BSGS
def baby_step_giant_step(P, a, p):
    """Алгоритм Baby-Step Giant-Step для определения порядка точки"""
    if P is None:
        return 1
    
    if p < 100:
        return get_point(P, a, p)
    
    # Шаг 1: Q = (p+1)P
    Q = scalar_multiply(P, p + 1, a, p)
    
    # Шаг 2: Выбираем m > ∜p
    m = int(math.ceil(p ** 0.25)) + 1
    if m > 10000:
        m = 10000
    
    # Baby steps: вычисляем и запоминаем точки jP для j = 0..m
    baby_steps = {}
    current = None
    for j in range(m + 1):
        if j == 0:
            current = None
        elif j == 1:
            current = P
        else:
            current = point_addition(current, P, a, p)
        baby_steps[current] = j
    
    # Вычисляем 2mP
    two_m_P = scalar_multiply(P, 2 * m, a, p)
    
    # Шаг 3: Вычисляем точки Q + k(2mP) для k = -m..m
    for k in range(-m, m + 1):
        # Вычисляем k*(2mP)
        k_times = scalar_multiply(two_m_P, k, a, p)
        
        # Вычисляем Q + k*(2mP)
        if Q is not None and k_times is not None:
            current = point_addition(Q, k_times, a, p)
        elif Q is not None:
            current = Q
        else:
            current = k_times
        
        # Проверяем совпадение с baby steps
        if current in baby_steps:
            j = baby_steps[current]
            M = p + 1 + 2 * m * k - j
            return M
        
        # Проверяем совпадение с -jP
        if current is not None:
            neg_current = point_negation(current, p)
            if neg_current in baby_steps:
                j = baby_steps[neg_current]
                M = p + 1 + 2 * m * k + j
                return M
    
    return None

def factorize(n):
    """Факторизация числа"""
    if n <= 1:
        return []
    
    factors = []
    temp = n
    
    # Проверяем делимость на 2
    while temp % 2 == 0:
        factors.append(2)
        temp //= 2
    
    # Проверяем делимость на нечетные числа
    d = 3
    while d * d <= temp:
        while temp % d == 0:
            factors.append(d)
            temp //= d
        d += 2
    
    if temp > 1:
        factors.append(temp)
    
    # Получаем различные простые множители
    unique_factors = []
    for f in factors:
        if f not in unique_factors:
            unique_factors.append(f)
    
    return unique_factors

def refine_order(P, M, a, p):
    """Уточнение порядка точки"""
    while True:
        prime_factors = factorize(M)
        changed = False
        
        for prime in prime_factors:
            k = M // prime
            Q = scalar_multiply(P, k, a, p)
            
            if Q is None:
                M = k
                changed = True
                break
        
        if not changed:
            break
    
    return M

def bsgs_algoritm(P, a, p):
    """Алгоритм больших и малых шагов ДЛЯ ПОРЯДКА ТОЧКИ"""
    if p < 100:
        return get_point(P, a, p)
    
    M = baby_step_giant_step(P, a, p)
    if not M:
        return None
    
    return refine_order(P, M, a, p)

def find_random_point(a, b, p, max_attempts=1000):
    """Найти случайную точку на кривой"""
    # Детерминированный поиск
    for x in range(min(200, p)):
        rhs = (pow(x, 3, p) + a * x + b) % p
        ls = legendre(rhs, p)
        
        if ls == 1:
            for y in range(p):
                if (y * y) % p == rhs:
                    return (x, y)
        elif ls == 0:
            return (x, 0)
    
    # Случайный поиск
    for _ in range(max_attempts):
        x = random.randint(0, p-1)
        rhs = (pow(x, 3, p) + a * x + b) % p
        ls = legendre(rhs, p)
        
        if ls == 1:
            for y in range(p):
                if (y * y) % p == rhs:
                    return (x, y)
        elif ls == 0:
            return (x, 0)
    
    # Полный перебор
    for x in range(p):
        rhs = (pow(x, 3, p) + a * x + b) % p
        ls = legendre(rhs, p)
        
        if ls == 1:
            for y in range(p):
                if (y * y) % p == rhs:
                    return (x, y)
        elif ls == 0:
            return (x, 0)
    
    return None

def hasse_bounds(p):
    """Вычисление границ Хассе"""
    sqrt_p = math.sqrt(p)
    lower = p + 1 - 2 * sqrt_p
    upper = p + 1 + 2 * sqrt_p
    return int(math.ceil(lower)), int(math.floor(upper))


#основные функции
def compute_curve_order_and_points(a, b, p):
    """Определение порядка группы точек и вычисление точек"""

    group_order = count_points_curve(a, b, p)
    
    if p < 5000:  # ИСПРАВЛЕНО: было 1000, теперь 5000
        # Для малых p находим ВСЕ точки
        points = compute_all_points_naitive(a, b, p)
        return group_order, points
    else:
        # Для больших p находим только некоторые точки
        points = []
        points_to_find = min(500, p // 10)
        
        # Для больших p ищем меньше точек для скорости
        if p > 10000:
            points_to_find = min(100, p // 100)
        
        # Ищем точки
        found = 0
        for x in range(p):
            if found >= points_to_find:
                break
            rhs = (pow(x, 3, p) + a * x + b) % p
            if legendre(rhs, p) == 1:
                for y in range(p):
                    if (y * y) % p == rhs:
                        points.append((x, y))
                        found += 1
                        break
            elif legendre(rhs, p) == 0:
                points.append((x, 0))
                found += 1
        
        points.append(None)
        return group_order, points

def find_point_of_prime_order(prime, a, b, p, group_order, max_attempts=200):  
    """Найти точку заданного простого порядка"""
    multiplier = group_order // prime
    
    for attempt in range(max_attempts):
        # Находим случайную точку
        x = random.randint(0, p-1)
        rhs = (pow(x, 3, p) + a * x + b) % p
        if legendre(rhs, p) == 1:
            for y in range(p):
                if (y * y) % p == rhs:
                    P = (x, y)
                    
                    # Вычисляем P' = (N/q) * P
                    P_prime = scalar_multiply(P, multiplier, a, p)
                    
                    if P_prime is not None:
                        check = scalar_multiply(P_prime, prime, a, p)
                        if check is None:
                            return P_prime
                    break
        elif legendre(rhs, p) == 0:
            P = (x, 0)
            P_prime = scalar_multiply(P, multiplier, a, p)
            if P_prime is not None:
                check = scalar_multiply(P_prime, prime, a, p)
                if check is None:
                    return P_prime
    
    return None


# задание 1
def build_and_research_curve(a, b, p):
    """Построение и исследование группы точек кривой"""
    print("\n" + "="*60)
    print(f"ЭЛЛИПТИЧЕСКАЯ КРИВАЯ E(F_{p})")
    print("="*60)
    
    print(f"Уравнение: {format_equation(a, b, p)}")
    print("-"*60)
    
    group_order, points = compute_curve_order_and_points(a, b, p)

    if points:
        # Форматируем точки
        formatted_points = [format_point(point, p) for point in points]
        
        # Сортируем точки
        def sort_key(point_str):
            if point_str == "O":
                return (2, 0)  # O идет последней
            x_str = point_str.split(',')[0][1:]  # Извлекаем x из строки "(x,y)"
            try:
                x = int(x_str)
            except ValueError:
                x = 0
            if x < 0:
                return (1, x)  # Отрицательные x
            else:
                return (0, x)  # Неотрицательные x
        
        formatted_points_sorted = sorted(formatted_points, key=sort_key)
        
        
        
        # Ограничиваем вывод для больших p
        if len(formatted_points_sorted) > 100 and p > 1000:
            print(f"Точки кривой (первые 100 из {len(points)-1}): {{" + ", ".join(formatted_points_sorted[:100]) + ", ...}")
        else:
            print(f"Точки кривой: {{" + ", ".join(formatted_points_sorted) + "}")
        print()
    
    if group_order is not None:
        print(f"Порядок группы: |G| = {group_order}")
        
        lower, upper = hasse_bounds(p)
        
        if lower <= group_order <= upper:
            print(f"Теорема Хассе: {lower} ≤ |G| ≤ {upper} (Порядок находится в границах Хассе)")
        else:
            print(f"Теорема Хассе: {lower} ≤ |G| ≤ {upper} (Порядок вне границ Хассе)")
    else:
        print("Не удалось определить порядок группы")

    if group_order and group_order > 0:
        divisors = find_divisors(group_order)
        print(f"\nДелители порядка: {divisors}")
        
        prime_divisors = [d for d in divisors if prime_number(d) and d > 1]
        if prime_divisors:
            print(f"Простые делители: {prime_divisors}")
         
    print("\n" + "="*60)
    
    return points, group_order

#задание 2
def compute_point_multiple(a, b, p):
    """Вычисление точки заданной кратности"""
    print("\n" + "="*60)
    print("ВЫЧИСЛЕНИЕ ТОЧКИ ЗАДАННОЙ КРАТНОСТИ")
    print("="*60)
    
    try:
        print(f"Кривая: {format_equation(a, b, p)}")
        print("\nВведите точку P:")
        x = int(input("x = "))
        y = int(input("y = "))
        
        n = int(input("\nВведите кратность n (nP): "))
        
        x_mod = x % p
        y_mod = y % p
        
        P = (x_mod, y_mod)
        
        if not point_curve(P, a, b, p):
            print(f"\nОшибка: Точка ({x_mod},{y_mod}) не лежит на кривой!")
            return
        
        print(f"\nP = {format_point(P, p)}")
        
        result = scalar_multiply(P, n, a, p)
        
        print(f"\nРЕЗУЛЬТАТ:")
        print(f"{n}P = {format_point(result, p) if result else 'O'}")
        
        if result:
            order = get_point(result, a, p)
            if order:
                print(f"Порядок результата: {order}")
    
    except Exception as e:
        print(f"Ошибка: {e}")


#задание 3
def find_prime_order_subgroups(points, a, b, p, group_order):
    """Нахождение подгрупп простого порядка"""
    print("\n" + "="*60)
    print("НАХОЖДЕНИЕ ПОДГРУПП ПРОСТОГО ПОРЯДКА")
    print("="*60)
    
    print(f"Кривая: {format_equation(a, b, p)}")
    print(f"Порядок группы: |G| = {group_order}")
    print("-"*60)
    
    if group_order is None or group_order <= 1:
        print("Группа тривиальна, нет нетривиальных подгрупп")
        return
    
    # Находим простые делители
    divisors = find_divisors(group_order)
    prime_divisors = [d for d in divisors if prime_number(d) and d > 1]
    
    if not prime_divisors:
        print("Нет простых делителей у порядка группы")
        return
    
    # Для малых p находим все точки
    if p < 5000:
        all_points = compute_all_points_naitive(a, b, p)
    else:
        all_points = points
    non_none_points = [p for p in all_points if p is not None]
    non_none_points.sort(key=lambda point: (point[0], point[1]))
    
  
    point_to_Pi = {}
    for i, point in enumerate(non_none_points, 1):
        point_to_Pi[point] = f"P{i}"
    point_to_Pi[None] = "O"
    

    point_orders_cache = {}
    
    # Для малых p используем перебор, для больших - BSGS
    for point in non_none_points:
        if p < 500:
            order = get_point(point, a, p, group_order * 2)
        else:
            order = bsgs_algoritm(point, a, p)
        point_orders_cache[point] = order
    
    # Ищем подгруппы для каждого простого делителя
    all_subgroups = []
    
    for prime in prime_divisors:
        subgroups_for_prime = []
        
        # Для малых p ищем среди всех точек
        if p < 5000:
            points_of_order = []
            for point in non_none_points:
                order = point_orders_cache.get(point)
                if order == prime:
                    points_of_order.append(point)
            
            # Для каждой точки создаем подгруппу
            for point in points_of_order:
                subgroup = set([None])
                current = point
                
                for i in range(1, prime):
                    if current is None:
                        break
                    subgroup.add(current)
                    current = point_addition(current, point, a, p)
                
                # Проверяем уникальность подгруппы
                is_unique = True
                for existing_subgroup in subgroups_for_prime:
                    if subgroup == existing_subgroup:
                        is_unique = False
                        break
                
                if is_unique:
                    subgroups_for_prime.append(subgroup)
        
        else:
            attempts = 0
            max_attempts = max(prime * 5, 200)  
            
            while attempts < max_attempts and len(subgroups_for_prime) < 3:
                point = find_point_of_prime_order(prime, a, b, p, group_order, 50)
                if point is None:
                    attempts += 1
                    continue
                
                # Создаем подгруппу
                subgroup = set([None])
                current = point
                
                for i in range(1, prime):
                    if current is None:
                        break
                    subgroup.add(current)
                    current = point_addition(current, point, a, p)
                
                # Проверка уникальности
                is_unique = True
                for existing_subgroup in subgroups_for_prime:
                    if subgroup == existing_subgroup:
                        is_unique = False
                        break
                
                if is_unique:
                    subgroups_for_prime.append(subgroup)
                
                attempts += 1
        
        if subgroups_for_prime:
            all_subgroups.append((prime, subgroups_for_prime))
    

    print("\n" + "="*60)
    print("РЕЗУЛЬТАТЫ:")
    print("="*60)
    
    if not all_subgroups:
        print("\nНе найдено подгрупп простого порядка")
        return
    
    for prime, subgroups in all_subgroups:
        if len(subgroups) == 1:
            # Только одна подгруппа этого порядка
            sub_name = f"H{prime}"
            subgroup = subgroups[0]
            
            # Находим образующие
            generators = []
            for point in subgroup:
                if point is not None and point in point_to_Pi:
                    order = point_orders_cache.get(point)
                    if order == prime:
                        generators.append(point_to_Pi[point])
            
            if generators:
                if len(generators) == 1:
                    print(f"\n{sub_name} = <{generators[0]}>")
                else:
                    gen_str = " = ".join([f"<{g}>" for g in generators[:3]])
                    if len(generators) > 3:
                        gen_str += " = ..."
                    print(f"\n{sub_name} = {gen_str}")
            else:
                print(f"\n{sub_name}:")
            
            # Элементы подгруппы
            sorted_subgroup = sorted(subgroup, key=lambda x: (
                x is None,
                0 if x is None else x[0],
                0 if x is None else x[1]
            ))
            
            elem_reprs = []
            for elem in sorted_subgroup:
                if elem is None:
                    elem_reprs.append("O")
                elif elem in point_to_Pi:
                    elem_reprs.append(f"{point_to_Pi[elem]} = {format_point(elem, p)}")
                else:
                    elem_reprs.append(format_point(elem, p))
            
            print(f"      = {{{', '.join(elem_reprs)}}}")
            
        else:
            # Несколько подгрупп одного порядка
            for i, subgroup in enumerate(subgroups, 1):
                sub_name = f"H{prime}_{i}"
                
                # Находим образующие
                generators = []
                for point in subgroup:
                    if point is not None and point in point_to_Pi:
                        order = point_orders_cache.get(point)
                        if order == prime:
                            generators.append(point_to_Pi[point])
                
                if generators:
                    if len(generators) == 1:
                        print(f"\n{sub_name} = <{generators[0]}>")
                    else:
                        gen_str = " = ".join([f"<{g}>" for g in generators[:3]])
                        if len(generators) > 3:
                            gen_str += " = ..."
                        print(f"\n{sub_name} = {gen_str}")
                else:
                    print(f"\n{sub_name}:")
                
                # Элементы подгруппы
                sorted_subgroup = sorted(subgroup, key=lambda x: (
                    x is None,
                    0 if x is None else x[0],
                    0 if x is None else x[1]
                ))
                
                elem_reprs = []
                for elem in sorted_subgroup:
                    if elem is None:
                        elem_reprs.append("O")
                    elif elem in point_to_Pi:
                        elem_reprs.append(f"{point_to_Pi[elem]} = {format_point(elem, p)}")
                    else:
                        elem_reprs.append(format_point(elem, p))
                
                print(f"      = {{{', '.join(elem_reprs)}}}")
    
    # ИНФОРМАЦИЯ О ГРУППЕ
    print("\n" + "="*60)
    print("ИНФОРМАЦИЯ О ГРУППЕ:")
    print(f"- Порядок группы: {group_order}")
    print(f"- Простые делители: {prime_divisors}")
    
    # Находим максимальный порядок элемента
    #max_order = 0
    #for point in non_none_points:
       # order = point_orders_cache.get(point)
      #  if order and order > max_order:
     #       max_order = order
    
    #if max_order == group_order:
      #  print(f"- Группа циклическая")
    #else:
     #   print(f"- Группа не циклическая (максимальный порядок элемента = {max_order})")
    
    print("="*60)


#главное меню
def get_input_parameters():
    """Получение входных параметров от пользователя"""
    print("\n" + "="*60)
    print("ВВОД ПАРАМЕТРОВ КРИВОЙ")
    print("="*60)
    
    while True:
        try:
            a = int(input("Введите параметр a: "))
            b = int(input("Введите параметр b: "))
            p = int(input("Введите простое число p (> 3): "))
            
            if p <= 3:
                print("Ошибка: p должно быть > 3")
                continue
            
            if not prime_number(p):
                print(f"Ошибка: {p} не является простым числом!")
                continue
            
            a_mod = a % p
            b_mod = b % p
            
            if not not_singular(a_mod, b_mod, p):
                print(f"Ошибка: Кривая сингулярна! Выберите другие параметры.")
                continue
            
            return a_mod, b_mod, p
            
        except ValueError:
            print("Ошибка ввода! Введите целые числа.")

def print_header():
    """Заголовок программы"""
    print("="*60)
    print("ПОСТРОЕНИЕ КРИПТОГРАФИЧЕСКИХ ОПЕРАЦИЙ")
    print("НА ЭЛЛИПТИЧЕСКИХ КРИВЫХ")
    print("="*60)

def main():
    """Главная функция программы"""
    print_header()
    
    a, b, p = None, None, None
    points, group_order = None, None
    
    while True:
        print("\n" + "="*60)
        print("МЕНЮ")
        print("="*60)
        
        if a is not None:
            print(f"Кривая: {format_equation(a, b, p)}")
            if group_order:
                print(f"Порядок группы: |G| = {group_order}")
            print("-"*60)
        
        print("1. Ввод параметров кривой")
        print("2. Построение и исследование группы точек")
        print("3. Вычисление точки заданной кратности")
        print("4. Нахождение подгрупп простого порядка")
        print("5. Выход")
        print("="*60)
        
        choice = input("\nВыбор: ").strip()
        
        if choice == "1":
            params = get_input_parameters()
            if params:
                a, b, p = params
                points, group_order = None, None
                print("\nПараметры установлены")
        
        elif choice == "2":
            if a is None:
                print("\nСначала введите параметры кривой!")
                continue
            
            result = build_and_research_curve(a, b, p)
            if result:
                points, group_order = result
        
        elif choice == "3":
            if a is None:
                print("\nСначала введите параметры кривой!")
                continue
            
            compute_point_multiple(a, b, p)
        
        elif choice == "4":
            if a is None:
                print("\nСначала введите параметры кривой!")
                continue
            
            if points is None or group_order is None:
                print("\nСначала постройте группу точек (пункт 2)!")
                continue
            
            find_prime_order_subgroups(points, a, b, p, group_order)
        
        elif choice == "5":
            print("\n" + "="*60)
            print("Выход из программы")
            print("="*60)
            break
        
        else:
            print("\nНеверный выбор!")

if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n\nПрограмма прервана пользователем")
    except Exception as e:
        print(f"\nКритическая ошибка: {e}")