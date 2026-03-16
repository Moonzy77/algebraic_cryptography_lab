import random

class Galois:
    def __init__(self, p, n, irreducible_poly=None):
        self.p = p
        self.n = n
        self.size = p ** n
        self.elements = self._generate_elements()
        
        if irreducible_poly is None:
            self.irreducible_poly = self._find_irreducible_poly()
        else:
            self.irreducible_poly = self.normalize_poly(irreducible_poly)

    
    def get_all_irreducible_polys(self):
        """Получить все неприводимые многочлены степени n"""
        return self.list_irreducible_polys()
    
    def list_irreducible_polys(self):
        """Найти все неприводимые многочлены заданной степени над полем"""
        
        irreducibles = []
        total = self.p ** (self.n + 1)
        
        # Перебираем все возможные многочлены степени n
        for i in range(total):
            # Генерируем коэффициенты многочлена
            coeffs = []
            num = i
            for _ in range(self.n + 1):
                coeffs.append(num % self.p)
                num //= self.p
            if coeffs[self.n] == 0:
                continue
            
            lead_coeff = coeffs[self.n]
            if lead_coeff != 1:
                inv_lead = None
                for x in range(1, self.p):
                    if (lead_coeff * x) % self.p == 1:
                        inv_lead = x
                        break
                
                if inv_lead is not None:
                    coeffs = [(c * inv_lead) % self.p for c in coeffs]
            if coeffs[0] == 0 and all(c == 0 for c in coeffs[1:self.n]):
                continue
            
            # Проверяем неприводимость
            if self._is_irreducible_simple(coeffs):
                irreducibles.append(coeffs)
        
        return irreducibles
    
    def _is_irreducible_simple(self, poly):
        """Проверка многочлена на неприводимость"""
        poly = self.normalize_poly(poly)
        degree = len(poly) - 1
        
        if degree <= 0:
            return False
        
        #Проверяем наличие корней в основном поле F_p
        for i in range(self.p):
            value = 0
            for power, coef in enumerate(poly):
                if coef != 0:
                    term_value = (coef * (i ** power)) % self.p
                    value = (value + term_value) % self.p
            
            if value == 0:
                return False  # Найден корень в F_p
        
        #Для небольших степеней можем проверить полным перебором
        if degree <= 4:
            return self._check_all_divisors(poly, degree)
        
        return True
    
    def _check_all_divisors(self, poly, degree):
        """Проверка всех возможных делителей для небольших степеней"""
        
        max_div_degree = degree // 2
        
        for div_degree in range(1, max_div_degree + 1):
   
            total_combinations = self.p ** (div_degree + 1)
            
            for i in range(total_combinations):
                # Генерируем коэффициенты делителя
                coeffs = []
                num = i
                for _ in range(div_degree + 1):
                    coeffs.append(num % self.p)
                    num //= self.p
                
              
                if coeffs[-1] == 0:
                    continue
                
                # Нормализуем делитель
                lead_coeff = coeffs[-1]
                if lead_coeff != 1:
                    inv_lead = None
                    for x in range(1, self.p):
                        if (lead_coeff * x) % self.p == 1:
                            inv_lead = x
                            break
                    if inv_lead is not None:
                        coeffs = [(c * inv_lead) % self.p for c in coeffs]
                
                # Проверяем делимость
                if self._divides_poly(poly, coeffs):
                    return False  # Если найден делитель
        
        return True  # Если делителей не найдено
    
    def _divides_poly(self, poly, divisor):
        """Проверяет, делится ли без остатка"""
        try:
            q, r = self._poly_division(poly, divisor)
            # Если остаток нулевой
            if len(r) == 1 and r[0] == 0:
                return True
            return False
        except:
            return False
    
    def _is_irreducible(self, poly):
        """Проверка многочлена на неприводимость"""
        return self._is_irreducible_simple(poly)
    
    def generate_irreducible_poly(self):
        """Генерация случайного неприводимого многочлена степени n для любого p"""
        # Пробуем найти неприводимые многочлены
        irreducibles = self.list_irreducible_polys()
        
        if irreducibles:
            return random.choice(irreducibles)
        
        # Если не нашли, используем стандартные для p=2 или общий вид
        if self.p == 2:
            if self.n == 1:
                return [1, 1]  # x + 1
            elif self.n == 2:
                return [1, 1, 1]  # x² + x + 1
            elif self.n == 3:
                return [1, 1, 0, 1]  # x³ + x + 1
            elif self.n == 4:
                return [1, 1, 0, 0, 1]  # x⁴ + x + 1
            elif self.n == 5:
                return [1, 0, 1, 0, 0, 1]  # x⁵ + x² + 1
            elif self.n == 6:
                return [1, 1, 0, 0, 0, 0, 1]  # x⁶ + x + 1
            elif self.n == 7:
                return [1, 1, 0, 0, 0, 0, 0, 1]  # x⁷ + x + 1
            elif self.n == 8:
                return [1, 1, 0, 0, 0, 1, 1, 0, 1]  # x⁸ + x⁴ + x³ + x + 1
        
       
        print(f"⚠ Для p={self.p}, n={self.n} используется многочлен x^{self.n} + 1")
        return [1] + [0] * (self.n - 1) + [1]
    
    def euler_phi(self, n):
        """Функция Эйлера"""
        result = n
        p = 2
        
        while p * p <= n:
            if n % p == 0:
                while n % p == 0:
                    n = n // p
                result -= result // p
            p += 1
        
        if n > 1:
            result -= result // n
        
        return result
    
    def find_primitive_elements(self):
        """Поиск образующих элементов мультипликативной группы"""
        primitives = []
        group_order = self.size - 1
        
        # Проверяем несколько первых элементов
        for i in range(1, min(50, self.size)):
            elem = self.elements[i]
            
            # Проверяем, что элемент не нулевой
            if self.normalize_poly(elem) == [0]:
                continue
            
            # Возводим элемент в степени
            powers = set()
            current = [1] + [0] * (self.n - 1)  # Единичный элемент
            
            for power in range(group_order):
                if power > 0:
                    current = self.multiply(current, elem)
                
                # Преобразуем в строку для сравнения
                current_str = str(self.normalize_poly(current))
                if current_str in powers:
                    break
                powers.add(current_str)
            
            # Если породили все элементы группы
            if len(powers) == group_order:
                primitives.append((i, elem))
        
        return primitives
    
    def get_element_decomposition(self, primitive):
        """Разложение элементов по степеням образующего"""
        print(f"\nРазложение элементов по степеням образующего {self.poly_to_str(primitive)}:")
        
        # Создаем таблицу соответствий
        decomposition = {}
        current = [1] + [0] * (self.n - 1)  
        
        for power in range(self.size - 1):
            decomposition[str(self.normalize_poly(current))] = power
            
            
            if power < 20:  
                print(f"g^{power} = {self.poly_to_str(current)}")
            
            # Умножаем для следующей степени
            current = self.multiply(current, primitive)
        
        return decomposition
    
    def _to_internal_format(self, poly):
        """Преобразование в внутренний формат (от младшей степени)"""
        poly = self.normalize_poly(poly)
        return list(reversed(poly))
    
    def _generate_elements(self):
        """Генерация всех элементов поля в виде многочленов степени < n"""
        elements = []
        for i in range(self.size):
            coeffs = []
            num = i
            for _ in range(self.n):
                coeffs.append(num % self.p)
                num //= self.p
            elements.append(coeffs)
        return elements
    
    def _find_irreducible_poly(self):
        """Поиск неприводимого многочлена степени n"""
        return self.generate_irreducible_poly()
    
    def normalize_poly(self, poly):
        """Нормализация многочлена - убираем ведущие нули"""
        if not poly:
            return [0]
        poly = poly[:]
        while len(poly) > 1 and poly[-1] == 0:
            poly.pop()
        return poly
    
    def poly_to_str(self, coeffs):
        """Преобразование коэффициентов в строку"""
        coeffs = self.normalize_poly(coeffs)
        
        if not coeffs or all(c == 0 for c in coeffs):
            return "0"
        
        terms = []
        for i, coef in enumerate(coeffs):
            if coef == 0:
                continue
                
            if i == 0:
                terms.append(f"{coef}")
            elif i == 1:
                if coef == 1:
                    terms.append("x")
                else:
                    terms.append(f"{coef}x")
            else:
                if coef == 1:
                    terms.append(f"x^{i}")
                else:
                    terms.append(f"{coef}x^{i}")
        
        terms.reverse()
        result = " + ".join(terms).replace(" + -", " - ")
        return result if result else "0"
    
    def str_to_poly(self, text):
        """Преобразование строки в коэффициенты"""
        text = text.strip()
        if not text or text == "0":
            return [0]
        
        text = text.replace(' ', '').replace('^', '').replace('*', '')
        text = text.replace('-', '+-')
        if text.startswith('+-'):
            text = text[2:]
        
        terms = text.split('+')
        coeff_dict = {}
        
        for term in terms:
            if not term:
                continue
            
            sign = 1
            if term.startswith('-'):
                sign = -1
                term = term[1:]
            
            if 'x' in term:
                parts = term.split('x')
                if not parts[0]:
                    coef = 1
                else:
                    coef = int(parts[0])
                
                if len(parts) > 1 and parts[1]:
                    power = int(parts[1])
                else:
                    power = 1
            else:
                coef = int(term)
                power = 0
            
            coeff_dict[power] = coeff_dict.get(power, 0) + (sign * coef)
        
        if not coeff_dict:
            return [0]
        
        max_power = max(coeff_dict.keys())
        coeffs = [0] * (max_power + 1)
        
        for power, coef in coeff_dict.items():
            coeffs[power] = coef % self.p
        
        return coeffs
    
    def add(self, a, b):
        """Сложение двух многочленов в поле Галуа"""
        a = self.normalize_poly(a)
        b = self.normalize_poly(b)
        
        max_len = max(len(a), len(b))
        result = [0] * max_len
        
        for i in range(max_len):
            a_val = a[i] if i < len(a) else 0
            b_val = b[i] if i < len(b) else 0
            result[i] = (a_val + b_val) % self.p
        
        return self.normalize_poly(result)
    
    def subtract(self, a, b):
        """Вычитание двух многочленов в поле Галуа"""
        a = self.normalize_poly(a)
        b = self.normalize_poly(b)
        
        max_len = max(len(a), len(b))
        result = [0] * max_len
        
        for i in range(max_len):
            a_val = a[i] if i < len(a) else 0
            b_val = b[i] if i < len(b) else 0
            result[i] = (a_val - b_val) % self.p
        
        return self.normalize_poly(result)
    
    def multiply(self, a, b):
        """Умножение двух многочленов в поле Галуа с приведением"""
        a = self.normalize_poly(a)
        b = self.normalize_poly(b)
        
        if a == [0] or b == [0]:
            return [0]
        
        # Умножение
        product = [0] * (len(a) + len(b) - 1)
        for i in range(len(a)):
            for j in range(len(b)):
                product[i + j] = (product[i + j] + a[i] * b[j]) % self.p
        
        # Приведение по модулю неприводимого многочлена
        remainder = self._poly_mod(product, self.irreducible_poly)
        
        while len(remainder) < self.n:
            remainder.append(0)
        
        return remainder[:self.n]
    
    def _poly_mod(self, a, b):
        """Деление многочленов с остатком"""
        a = a[:]
        b = b[:]
        
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        while len(b) > 1 and b[-1] == 0:
            b.pop()
        
        deg_a = len(a) - 1
        deg_b = len(b) - 1
        
        if deg_a < deg_b:
            return a
        
        lead_coeff = b[deg_b]
        if lead_coeff != 1:
            inv_lead = None
            for x in range(1, self.p):
                if (lead_coeff * x) % self.p == 1:
                    inv_lead = x
                    break
            if inv_lead is not None:
                b = [(coeff * inv_lead) % self.p for coeff in b]
                a = [(coeff * inv_lead) % self.p for coeff in a]
        
        for i in range(deg_a - deg_b, -1, -1):
            if a[i + deg_b] != 0:
                factor = a[i + deg_b]
                for j in range(deg_b + 1):
                    a[i + j] = (a[i + j] - factor * b[j]) % self.p
        
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        
        return a
    
    def find_inverse(self, element):
        """Нахождение обратного элемента через расширенный алгоритм Евклида"""
        element = self.normalize_poly(element)
        
        if element == [0]:
            return None
        
        gcd, u, _ = self._extended_euclidean(element, self.irreducible_poly)
        
        if len(gcd) != 1 or gcd[0] != 1:
            return None
        
        u = [coeff % self.p for coeff in u]
        
        if len(u) > self.n:
            u = self._poly_mod(u, self.irreducible_poly)
        
        while len(u) < self.n:
            u.append(0)
        
        return u
    
    def _extended_euclidean(self, a, b):
        """Расширенный алгоритм Евклида для многочленов"""
        x0, x1 = [1], [0]
        y0, y1 = [0], [1]
        
        while len(b) > 1 or b[0] != 0:
            q, r = self._poly_division(a, b)
            
            q_x1 = self._multiply_simple(q, x1)
            q_y1 = self._multiply_simple(q, y1)
            
            x_next = self.subtract(x0, q_x1)
            y_next = self.subtract(y0, q_y1)
            
            a, b = b, r
            x0, x1 = x1, x_next
            y0, y1 = y1, y_next
        
        return a, x0, y0
    
    def _multiply_simple(self, a, b):
        """Умножение без приведения (вспомогательное)"""
        result = [0] * (len(a) + len(b) - 1)
        for i in range(len(a)):
            for j in range(len(b)):
                result[i + j] = (result[i + j] + a[i] * b[j]) % self.p
        return result
    
    def _poly_division(self, a, b):
        """Деление многочленов с возвратом частного и остатка"""
        a = a[:]
        b = b[:]
        
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        while len(b) > 1 and b[-1] == 0:
            b.pop()
        
        deg_a = len(a) - 1
        deg_b = len(b) - 1
        
        if deg_b == -1:
            raise ValueError("деление на нулевой многочлен")
        
        if deg_a < deg_b:
            return [0], a
        
        lead_coeff = b[deg_b]
        inv_lead = None
        for x in range(1, self.p):
            if (lead_coeff * x) % self.p == 1:
                inv_lead = x
                break
        
        if inv_lead is None and lead_coeff != 0:
            raise ValueError(f"Не удалось найти обратный к {lead_coeff} в поле F_{self.p}")
        
        q = [0] * (deg_a - deg_b + 1)
        
        for i in range(deg_a - deg_b, -1, -1):
            if a[i + deg_b] != 0:
                factor = (a[i + deg_b] * inv_lead) % self.p
                q[i] = factor
                
                for j in range(deg_b + 1):
                    a[i + j] = (a[i + j] - factor * b[j]) % self.p
        
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        while len(q) > 1 and q[-1] == 0:
            q.pop()
        
        return q, a
    
    def display_elements(self):
        """Отображение всех элементов поля"""
        print(f"\n{'='*60}")
        print(f"ВСЕ ЭЛЕМЕНТЫ ПОЛЯ F_{{{self.p}}}^{{{self.n}}} = F_{{{self.size}}}")
        print(f"Неприводимый многочлен: {self.poly_to_str(self.irreducible_poly)}")
        print(f"{'='*60}")
        
        # Для больших полей показываем только часть
        
        cols = 1
        rows = (self.size + cols - 1) // cols
            
        for row in range(rows):
            line = ""
            for col in range(cols):
                idx = row + col * rows
                if idx < self.size:
                    elem = self.elements[idx]
                    line += f"{idx:4d}: {self.poly_to_str(elem):15}"
            print(line)


class AffineCipher:
    def __init__(self, field):
        self.field = field
        self.alphabet = self._create_alphabet()
        self.alphabet_map = {char: idx for idx, char in enumerate(self.alphabet)}
        
        # ограничиваем работу первыми len(alphabet) элементами
        self.limit_to_alphabet = (self.field.size > 128 and len(self.alphabet) <= 160)
    
    def _create_alphabet(self):
        """Создание алфавита"""
        base_chars = []
        
        # Русские строчные (33)
        base_chars.extend("абвгдеёжзийклмнопрстуфхцчшщъыьэюя")
        
        # Русские заглавные (33)
        base_chars.extend("АБВГДЕЁЖЗИЙКЛМНОПРСТУФХЦЧШЩЪЫЬЭЮЯ")
        
        # Английские строчные (26)
        base_chars.extend("abcdefghijklmnopqrstuvwxyz")
        
        # Английские заглавные (26)
        base_chars.extend("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
        
        # Цифры (10)
        base_chars.extend("0123456789")
        
        # Знаки препинания (20)
        base_chars.extend([".", ",", "!", "?", "-", ":", ";"])
        # Кавычки
        base_chars.extend(['"', "'"])
        # Скобки!
        base_chars.extend(["(", ")", "[", "]", "{", "}"])
        # Математические и другие
        base_chars.extend(["<", ">", "@", "#", "$", "%", "^", "&", "*", "_", "+", "="])
        # Слэши и другие
        base_chars.extend(["|", "\\", "/", "~", "`"])
        # Пробел
        #base_chars.append(" ")
        
        # Если поле меньше алфавита - обрезаем
        if self.field.size < len(base_chars):
            return base_chars[:self.field.size]
        
        return base_chars  # Всегда возвращаем 160 символов
    
    def _find_element_index(self, element):
        """Найти индекс элемента в списке элементов поля"""
        elem_norm = self.field.normalize_poly(element)
        for i, elem in enumerate(self.field.elements):
            if self.field.normalize_poly(elem) == elem_norm:
                return i
        return -1
    
    def char_to_code(self, char):
        """Преобразование символа в код - только для букв и цифр"""
        # Если это пробел или знак препинания - возвращаем -1 (специальный код)
        punctuation_and_space = " .,!?-:;\"'()[]{}<>@#$%^&*_+=|\\/~`"
        if char in punctuation_and_space:
            return -1  # Специальный код для не шифрования
        
        # Только для букв и цифр
        if char in self.alphabet_map:
            return self.alphabet_map[char]
        
        # Попробуем нижний регистр
        if char.lower() in self.alphabet_map:
            return self.alphabet_map[char.lower()]
        
        return 0  # Если не нашли, то оставляем первый символ

    def code_to_char(self, code):
        """Преобразование кода в символ"""
        if code == -1:
            return ' '  
        
        if 0 <= code < len(self.alphabet):
            return self.alphabet[code]
        
        return '?'  # Символ по умолчанию
    
    def show_alphabet_complete(self):
        """Показать весь алфавит полностью"""
        print(f"\n{'='*80}")
        print(f"АЛФАВИТ ДЛЯ ПОЛЯ F_{{{self.field.p}}}^{{{self.field.n}}} = F_{{{self.field.size}}}")
        print(f"Размер алфавита: {len(self.alphabet)} символов")
        if self.limit_to_alphabet:
            print("⚠ РЕЖИМ: Работаем только с первыми элементами поля (поле > 2^7)")
        print(f"{'='*80}")
        
        cols = 6
        rows = (len(self.alphabet) + cols - 1) // cols
        
        for row in range(rows):
            line = ""
            for col in range(cols):
                idx = row + col * rows
                if idx < len(self.alphabet):
                    char = self.alphabet[idx]
                    if len(char) > 1:
                        char_repr = char
                    else:
                        char_repr = f"'{char}'"
                    line += f"{idx:4d}: {char_repr:12}  "
            if line:
                print(line)
    
    def input_keys(self):
        """Ввод ключей с клавиатуры"""
        print(f"\nВвод ключей для аффинного шифра")
        print(f"Поле: F_{{{self.field.p}}}^{{{self.field.n}}} = F_{{{self.field.size}}}")
        print(f"Алфавит: {len(self.alphabet)} символов")
        
        if self.limit_to_alphabet:
            print(f"⚠ Внимание: поле > 2^7, ключи должны быть из первых {len(self.alphabet)} элементов!")
        
        print(f"\nВсе элементы поля:")
        self.field.display_elements()
        
        while True:
            alpha_str = input("\nВведите ключ α: ").strip()
            if not alpha_str:
                print("Ключ не может быть пустым!")
                continue
            
            try:
                alpha = self.field.str_to_poly(alpha_str)
                print(f"α = {self.field.poly_to_str(alpha)}")
                
                if self.field.normalize_poly(alpha) == [0]:
                    print("Ошибка: α не может быть равным 0")
                    continue
                
                # Проверяем что a в пределах алфавита (если нужно)
                if self.limit_to_alphabet:
                    alpha_idx = self._find_element_index(alpha)
                    if alpha_idx >= len(self.alphabet):
                        continue
                
                alpha_inv = self.field.find_inverse(alpha)
                if alpha_inv is None:
                    print("Ошибка: α не имеет обратного элемента")
                    continue
                
                # Проверяем, что a*a^-1 = 1
                check = self.field.multiply(alpha, alpha_inv)
                if self.field.normalize_poly(check) != [1] + [0] * (self.field.n - 1):
                    print("Ошибка: α·α⁻¹ ≠ 1")
                    continue
                
                print(f"α⁻¹ = {self.field.poly_to_str(alpha_inv)}")
                break
                
            except Exception as e:
                print(f"Ошибка: {e}")
        
        while True:
            beta_str = input("\nВведите ключ β: ").strip()
            if not beta_str:
                print("Ключ не может быть пустым!")
                continue
            
            try:
                beta = self.field.str_to_poly(beta_str)
                print(f"β = {self.field.poly_to_str(beta)}")
                
                # Проверяем что b в пределах алфавита (если нужно)
                if self.limit_to_alphabet:
                    beta_idx = self._find_element_index(beta)
                    if beta_idx >= len(self.alphabet):
                        print(f"Ошибка: β имеет индекс {beta_idx}")
                        print(f"Для полей > 2^7 β должен быть из первых {len(self.alphabet)} элементов!")
                        continue
                
                break
                
            except Exception as e:
                print(f"Ошибка: {e}")
        
        print(f"\n✓ Ключи успешно установлены!")
        print(f"α = {self.field.poly_to_str(alpha)}")
        print(f"β = {self.field.poly_to_str(beta)}")
        print(f"α⁻¹ = {self.field.poly_to_str(alpha_inv)}")
        
        return alpha, beta, alpha_inv
    
    def generate_keys(self):
        """Генерация случайных ключей"""
        print(f"\nГенерация случайных ключей...")
        print(f"Поле: {self.field.size} элементов")
        print(f"Алфавит: {len(self.alphabet)} символов")
        
        # Определяем диапазон для ключей
        max_idx = self.field.size - 1
        if self.limit_to_alphabet:
            max_idx = len(self.alphabet) - 1
            print(f"Ограничение: ключи из первых {len(self.alphabet)} элементов")
        
        # Находим обратимые элементы в допустимом диапазоне
        invertible_elements = []
        for i in range(1, min(max_idx + 1, 200)):
            elem = self.field.elements[i]
            inverse = self.field.find_inverse(elem)
            if inverse is not None:
                # Проверяем умножением
                check = self.field.multiply(elem, inverse)
                if self.field.normalize_poly(check) == [1] + [0] * (self.field.n - 1):
                    invertible_elements.append(elem)
        
        if not invertible_elements:
            print("Не удалось найти обратимые элементы! Используем α=1")
            alpha = [1] + [0] * (self.field.n - 1)
            alpha_inv = alpha[:]
        else:
            alpha = random.choice(invertible_elements)
            alpha_inv = self.field.find_inverse(alpha)
        
        # b в том же диапазоне
        beta_idx = random.randint(0, max_idx)
        beta = self.field.elements[beta_idx]
        
        print(f"\n✓ Ключи сгенерированы:")
        print(f"α = {self.field.poly_to_str(alpha)}")
        print(f"β = {self.field.poly_to_str(beta)}")
        print(f"α⁻¹ = {self.field.poly_to_str(alpha_inv)}")
        
        return alpha, beta, alpha_inv
    
    def encrypt_char(self, char_code, alpha, beta):
        """Шифрование - ВСЕГДА по модулю"""
        if char_code < 0 or char_code >= len(self.alphabet):
            return 0
        
        elem_idx = char_code % len(self.alphabet) 
        x = self.field.elements[elem_idx]
        
        alpha_x = self.field.multiply(alpha, x)
        y = self.field.add(alpha_x, beta)
        
        y_norm = self.field.normalize_poly(y)
        y_idx = 0
        for i, elem in enumerate(self.field.elements):
            if self.field.normalize_poly(elem) == y_norm:
                y_idx = i
                break
        
        return y_idx % len(self.alphabet) 
    
    def decrypt_char(self, char_code, alpha_inv, beta):
        """Дешифрование одного символа"""
        if char_code < 0 or char_code >= len(self.alphabet):
            return 0
        
        # Символ -> элемент поля
        elem_idx = char_code
        y = self.field.elements[elem_idx]
        
        # дешифрование
        y_minus_beta = self.field.subtract(y, beta)
        x = self.field.multiply(alpha_inv, y_minus_beta)
        
        # Находим индекс x в поле
        x_norm = self.field.normalize_poly(x)
        x_idx = 0
        for i, elem in enumerate(self.field.elements):
            if self.field.normalize_poly(elem) == x_norm:
                x_idx = i
                break
        
        # Если поле > 2^7 и алфавит <= 160, ограничиваем результат
        if self.limit_to_alphabet:
            # Гарантируем что результат в пределах алфавита
            if x_idx >= len(self.alphabet):
                # Берем ближайший допустимый элемент
                x_idx = x_idx % len(self.alphabet)
        
        return x_idx
    
    def encrypt_text(self, text, alpha, beta):
        """Шифрование текста - знаки препинания и пробел остаются как есть"""
        print(f"\n{'='*60}")
        print("ПРОЦЕСС ШИФРОВАНИЯ")
        print('='*60)
        print(f"Открытый текст: '{text}'")
        print(f"Длина текста: {len(text)} символов")
        
        # Определяем какие символы НЕ шифруем
        punctuation_and_space = " .,!?-:;\"'()[]{}<>@#$%^&*_+=|\\/~`"
        
        encrypted_chars = []
        
        for char in text:
            # Если это пробел или знак препинания - оставляем как есть
            if char in punctuation_and_space:
                encrypted_chars.append(char)
                continue
            
            char_code = self.char_to_code(char)
            encrypted_code = self.encrypt_char(char_code, alpha, beta)
            encrypted_char = self.code_to_char(encrypted_code)
            encrypted_chars.append(encrypted_char)
        
        encrypted_text = ''.join(encrypted_chars)
        
        print(f"\n✓ Шифрование завершено!")
        print(f"Шифртекст: '{encrypted_text}'")
        print(f"Примечание: знаки препинания и пробел не шифруются")
        
        return encrypted_text

    def decrypt_text(self, text, alpha_inv, beta):
        """Дешифрование текста - знаки препинания и пробел остаются как есть"""
        print(f"\n{'='*60}")
        print("ПРОЦЕСС РАСШИФРОВАНИЯ")
        print('='*60)
        print(f"Шифртекст: '{text}'")
        print(f"Длина текста: {len(text)} символов")
        
        #НЕ дешифруем
        punctuation_and_space = " .,!?-:;\"'()[]{}<>@#$%^&*_+=|\\/~`"
        
        decrypted_chars = []
        
        for char in text:
            # Если это пробел или знак препинания - оставляем как есть
            if char in punctuation_and_space:
                decrypted_chars.append(char)
                continue
            
            char_code = self.char_to_code(char)
            decrypted_code = self.decrypt_char(char_code, alpha_inv, beta)
            decrypted_char = self.code_to_char(decrypted_code)
            decrypted_chars.append(decrypted_char)
        
        decrypted_text = ''.join(decrypted_chars)
        
        print(f"\n✓ Дешифрование завершено!")
        print(f"Открытый текст: '{decrypted_text}'")
        print(f"Примечание: знаки препинания и пробел не дешифровались")
        
        return decrypted_text

def galois_field_tool():
    """Инструмент для работы с полями Галуа"""
    print("\n" + "="*60)
    print("ИНСТРУМЕНТ ДЛЯ ПОСТРОЕНИЯ И ИССЛЕДОВАНИЯ ПОЛЕЙ ГАЛУА")
    print("="*60)
    
    print("\nВведите параметры поля Галуа:")
    p = int(input("Введите p: "))
    n = int(input("Введите n: "))
    
    field_size = p ** n
    print(f"\nСоздание поля F_{{{p}}}^{{{n}}} = F_{{{field_size}}}...")
    
    print("\nВыберите способ задания неприводимого многочлена:")
    print("1. Генерация неприводимого многочлена")
    print("2. Ввести многочлен вручную")
    
    poly_choice = input("Выбор: ")
    
    irreducible_poly = None
    
    if poly_choice == "1":
        print(f"\nГенерация неприводимого многочлена степени {n} над F_{p}...")
        
        # Создаем временное поле для поиска
        temp_field = Galois(p, n)
        
        # Получаем все неприводимые многочлены
        irreducibles = temp_field.get_all_irreducible_polys()
        
        if not irreducibles:
            print(f"\n✗ Не удалось найти неприводимые многочлены для p={p}, n={n}")
            print("Используется стандартная генерация...")
            
            # Используем стандартные неприводимые многочлены для p=2
            if p == 2:
                if n == 1:
                    irreducible_poly = [1, 1]  # x + 1
                elif n == 2:
                    irreducible_poly = [1, 1, 1]  # x² + x + 1
                elif n == 3:
                    irreducible_poly = [1, 1, 0, 1]  # x³ + x + 1
                elif n == 4:
                    irreducible_poly = [1, 1, 0, 0, 1]  # x⁴ + x + 1
                elif n == 5:
                    irreducible_poly = [1, 0, 1, 0, 0, 1]  # x⁵ + x² + 1
                elif n == 6:
                    irreducible_poly = [1, 1, 0, 0, 0, 0, 1]  # x⁶ + x + 1
                elif n == 7:
                    irreducible_poly = [1, 1, 0, 0, 0, 0, 0, 1]  # x⁷ + x + 1
                elif n == 8:
                    irreducible_poly = [1, 1, 0, 0, 0, 1, 1, 0, 1]  # x⁸ + x⁴ + x³ + x + 1
                else:
                    irreducible_poly = [1] + [0] * (n - 1) + [1]  # x^n + 1
            else:
                irreducible_poly = [1] + [0] * (n - 1) + [1]  # x^n + 1
            
            print(f"Используется многочлен: {temp_field.poly_to_str(irreducible_poly)}")
            
        else:
            # Выбираем случайный многочлен
            irreducible_poly = random.choice(irreducibles)
            print(f"Сгенерирован многочлен: {temp_field.poly_to_str(irreducible_poly)}")
    
    elif poly_choice == "2":
        print(f"\nВведите неприводимый многочлен степени {n} над F_{p}")
        
        
        while True:
            poly_str = input("f(x) = ")
            
            try:
                # Создаем временное поле для проверки
                temp_field = Galois(p, n)
                irreducible_poly = temp_field.str_to_poly(poly_str)
                
                # Проверяем степень
                if len(irreducible_poly) - 1 != n:
                    print(f"Ошибка: степень многочлена должна быть {n}")
                    print(f"Ваша степень: {len(irreducible_poly) - 1}")
                    continue
                
                # Проверяем, что старший коэффициент = 1
                if irreducible_poly[-1] != 1:
                    print(f"Ошибка: старший коэффициент должен быть 1")
                    print(f"Ваш старший коэффициент: {irreducible_poly[-1]}")
                    continue
                
                # Проверяем на неприводимость
                if not temp_field._is_irreducible(irreducible_poly):
                    print(f"Ошибка: многочлен {temp_field.poly_to_str(irreducible_poly)} является приводимым!")
                    print("Пожалуйста, введите неприводимый многочлен.")
                    continue
                
                print(f"✓ Многочлен {temp_field.poly_to_str(irreducible_poly)} является неприводимым")
                break
                
            except Exception as e:
                print(f"Ошибка: {e}")
    
    else:
        print("Неверный выбор! Используется случайная генерация.")
        # Создаем поле со случайным многочленом
        field = Galois(p, n)
        irreducible_poly = field.irreducible_poly
    
    if irreducible_poly is not None:
        field = Galois(p, n, irreducible_poly)
    else:
        field = Galois(p, n)
    
    print(f"\n✓ Поле F_{{{p}}}^{{{n}}} успешно создано!")
    print(f"Неприводимый многочлен: f(x) = {field.poly_to_str(field.irreducible_poly)}")
    print(f"Количество элементов: {field.size}")
    
    while True:
        print(f"\n" + "-"*60)
        print(f"ИНСТРУМЕНТ ПОЛЯ ГАЛУА: F_{{{p}}}^{{{n}}} = F_{{{field.size}}}")
        print("-"*60)
        print("1. Информация о поле")
        print("2. Сложение/умножение многочленов")
        print("3. Образующие элементы группы")
        print("4. Дополнительно")
        print("0. Вернуться в главное меню")
        
        choice = input("\nВыберите действие: ")
        
        if choice == "1":
            while True:
                print(f"\n{'='*60}")
                print("ИНФОРМАЦИЯ О ПОЛЕ")
                print('='*60)
                print("1. Подробная информация")
                print("2. Показать все элементы поля")
                print("0. Назад")
                sub_choice = input("\nВыберите операцию: ")
                if sub_choice == "1":
                    print(f"\n{'='*60}")
                    print(f"ПОДРОБНАЯ ИНФОРМАЦИЯ О ПОЛЕ F_{{{p}}}^{{{n}}}")
                    print('='*60)
                    print(f"Характеристика поля: {p}")
                    print(f"Степень расширения: {n}")
                    print(f"Количество элементов: {field.size}")
                    print(f"Неприводимый многочлен: f(x) = {field.poly_to_str(field.irreducible_poly)}")
                    print(f"\nМультипликативная группа F_{{{p}}}^{{{n}}}*:")
                    print(f"Порядок группы: {field.size - 1}")
                    
                    # Показываем количество образующих элементов
                    phi = field.euler_phi(field.size - 1)
                    print(f"Количество образующих элементов: φ({field.size - 1}) = {phi}")
                elif sub_choice == "2":
                    field.display_elements()
                    input("\nНажмите Enter для продолжения...")
                elif sub_choice == "0":
                    break
            
        elif choice == "2":
            while True:
                print(f"\n{'='*60}")
                print("ОПЕРАЦИИ НАД МНОГОЧЛЕНАМИ В ПОЛЕ ГАЛУА")
                print('='*60)
                print("1. Сложение многочленов")
                print("2. Умножение многочленов")
                print("0. Назад")
                
                sub_choice = input("\nВыберите операцию: ")
                
                if sub_choice == "1":
                    print("\nСЛОЖЕНИЕ МНОГОЧЛЕНОВ В ПОЛЕ ГАЛУА")
                    a_str = input("Введите первый многочлен: ")
                    b_str = input("Введите второй многочлен: ")
                    
                    try:
                        a = field.str_to_poly(a_str)
                        b = field.str_to_poly(b_str)
                        result = field.add(a, b)
                        
                        print(f"\nРезультат сложения:")
                        print(f"({field.poly_to_str(a)}) + ({field.poly_to_str(b)}) = {field.poly_to_str(result)}")
                    except Exception as e:
                        print(f"Ошибка: {e}")
                    
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "2":
                    print("\nУМНОЖЕНИЕ МНОГОЧЛЕНОВ В ПОЛЕ ГАЛУА")
                    a_str = input("Введите первый многочлен: ")
                    b_str = input("Введите второй многочлен: ")
                    
                    try:
                        a = field.str_to_poly(a_str)
                        b = field.str_to_poly(b_str)
                        result = field.multiply(a, b)
                        
                        print(f"\nРезультат умножения:")
                        print(f"({field.poly_to_str(a)}) × ({field.poly_to_str(b)}) = {field.poly_to_str(result)}")
                        
                        # Проверяем, является ли элемент обратимым
                        if result == [1] + [0] * (field.n - 1):
                            print("✓ Произведение равно 1 - элементы обратны друг другу!")
                    except Exception as e:
                        print(f"Ошибка: {e}")
                    
                    input("\nНажмиte Enter для продолжения...")
                
                elif sub_choice == "0":
                    break
        
        
        
        elif choice == "3":
            while True:
                print(f"\n{'='*60}")
                print(f"ОБРАЗУЮЩИЕ ЭЛЕМЕНТЫ МУЛЬТИПЛИКАТИВНОЙ ГРУППЫ F_{{{p}}}^{{{n}}}*")
                print('='*60)
                print("1. Найти образующие элементы")
                print("2. Разложение элементов по степеням образующего")
                print("0. Назад")
                
                sub_choice = input("\nВыберите действие: ")
                
                if sub_choice == "1":
                    print(f"\nПоиск образующих элементов группы F_{{{p}}}^{{{n}}}*")
                    print(f"Порядок группы: {field.size - 1}")
                    
                    primitives = field.find_primitive_elements()
                    
                    if not primitives:
                        print("✗ Не удалось найти образующие элементы")
                    else:
                        print(f"\n✓ Найдено {len(primitives)} образующих элементов:")
                        
                        # Показываем все образующие
                        for idx, (index, element) in enumerate(primitives, 1):
                            print(f"{idx:3d}. {field.poly_to_str(element)}")
                        
                        
                        if len(primitives) > 20:
                            print(f"\n(показаны все {len(primitives)} образующих)")
                    
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "2":
                    print("\nРАЗЛОЖЕНИЕ ЭЛЕМЕНТОВ ГРУППЫ ПО СТЕПЕНЯМ ОБРАЗУЮЩЕГО")
                    
                    # Сначала находим образующие
                    primitives = field.find_primitive_elements()
                    if not primitives:
                        print("✗ Не удалось найти образующие элементы!")
                        input("\nНажмите Enter для продолжения...")
                        continue
                    
                    # Показываем ВСЕ образующие элементы
                    print(f"\nНайдено {len(primitives)} образующих элементов:")
                    for idx, (index, element) in enumerate(primitives[:50], 1):  # Показываем первые 50
                        print(f"{idx:3d}. {field.poly_to_str(element)}")
                    
                    if len(primitives) > 50:
                        print(f"... и еще {len(primitives) - 50} образующих")
                        print("(будут доступны только первые 50 для выбора)")
                    
                    try:
                        max_choice = min(50, len(primitives))
                        choice_num = int(input(f"\nВыберите номер образующего (1-{max_choice}): "))
                        if 1 <= choice_num <= max_choice:
                            primitive_element = primitives[choice_num - 1][1]
                            
                            # Получаем разложение
                            decomposition = field.get_element_decomposition(primitive_element)
                            print(f"\n✓ Разложение получено для образующего {field.poly_to_str(primitive_element)}")
                        else:
                            print(f"Неверный номер! Должен быть от 1 до {max_choice}")
                    except ValueError:
                        print("Ошибка ввода! Введите число.")
                    
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "0":
                    break
        
        elif choice == "4":
            while True:
                print(f"\n{'='*60}")
                print(f"ДОПОЛНИТЕЛЬНО")
                print('='*60)
                print("1. Поиск обратного элемента")
                print("2. Работа с неприводимыми многочленами")
                print("0. Назад")
                
                sub_choice = input("\nВыберите действие: ")
                if sub_choice == "1":
                    print("\nПОИСК ОБРАТНОГО ЭЛЕМЕНТА")
                    poly_str = input("Введите многочлен: ")
                    
                    try:
                        element = field.str_to_poly(poly_str)
                        
                        print(f"\nПоиск обратного к элементу:")
                        print(f"Элемент: {field.poly_to_str(element)}")
                        
                        inverse = field.find_inverse(element)
                        
                        if inverse is None:
                            print(f"✗ Элемент {field.poly_to_str(element)} не имеет обратного (нулевой элемент)")
                        else:
                            print(f"\n✓ Обратный элемент найден:")
                            print(f"({field.poly_to_str(element)})⁻¹ = {field.poly_to_str(inverse)}")
                            
                            # Проверяем умножением
                            product = field.multiply(element, inverse)
                            
                            print(f"\nПроверка умножением:")
                            print(f"({field.poly_to_str(element)}) × ({field.poly_to_str(inverse)}) = {field.poly_to_str(product)}")
                            
                            if product == [1] + [0] * (field.n - 1):
                                print("✓ Проверка пройдена: произведение равно 1")
                            else:
                                print("✗ Ошибка: произведение не равно 1!")
                    except Exception as e:
                        print(f"Ошибка: {e}")
                    
                    input("\nНажмите Enter для продолжения...")
                elif sub_choice == "2":
                    while True:
                        print(f"\n{'='*60}")
                        print("РАБОТА С НЕПРИВОДИМЫМИ МНОГОЧЛЕНАМИ")
                        print('='*60)
                        print("1. Проверить многочлен на неприводимость")
                        print("2. Найти все неприводимые многочлены степени {}".format(n))
                        print("0. Назад")
                        
                        sub_choice = input("\nВыберите действие: ")
                        
                        if sub_choice == "1":
                            print("\nПРОВЕРКА МНОГОЧЛЕНА НА НЕПРИВОДИМОСТЬ")
                            poly_str = input("Введите многочлен для проверки: ")
                            
                            try:
                                poly = field.str_to_poly(poly_str)
                                degree = len(poly) - 1
                                
                                print(f"\nПроверка многочлена: {field.poly_to_str(poly)}")
                                print(f"Степень: {degree}")
                                print(f"Поле: F_{p}")
                                
                                is_irred = field._is_irreducible(poly)
                                
                                if is_irred:
                                    print("✓ Результат: МНОГОЧЛЕН НЕПРИВОДИМ")
                                else:
                                    print("✗ Результат: МНОГОЧЛЕН ПРИВОДИМ")
                            except Exception as e:
                                print(f"Ошибка: {e}")
                            
                            input("\nНажмите Enter для продолжения...")
                        
                        elif sub_choice == "2":
                            print("\nПОИСК ВСЕХ НЕПРИВОДИМЫХ МНОГОЧЛЕНОВ СТЕПЕНИ {}".format(n))
                            
                            irreducibles = field.get_all_irreducible_polys()
                            
                            if irreducibles:
                                print(f"\n✓ Найдено {len(irreducibles)} неприводимых многочлена:")
                                print("(эти многочлены можно использовать при создании поля)")
                                
                                cols = 2
                                rows = (len(irreducibles) + cols - 1) // cols
                                
                                for row in range(rows):
                                    line = ""
                                    for col in range(cols):
                                        idx = row + col * rows
                                        if idx < len(irreducibles):
                                            poly = irreducibles[idx]
                                            line += f"{idx+1:3d}. {field.poly_to_str(poly):20} "
                                    if line:
                                        print(line)
                            else:
                                print(f"✗ Не удалось найти неприводимые многочлены степени {n} над F_{p}")
                            
                            input("\nНажмите Enter для продолжения...")
                        
                        elif sub_choice == "0":
                            break
                elif sub_choice == "0":
                    break
        
        
        elif choice == "0":
            print(f"\nВозврат в главное меню...")
            break
        
        else:
            print("Неверный выбор!")
            input("\nНажмите Enter для продолжения...")

def affine_cipher_tool():
    """Аффинный шифр над полем Галуа"""
    print("\n" + "="*60)
    print("АФФИННЫЙ ШИФР НАД ПОЛЕМ ГАЛУА")
    print("="*60)
    
    print("\nВыберите размер поля для шифра:")
    
    p = int(input("Введите p: "))
    n = int(input("Введите n: "))
    field_size = p ** n
    
    print(f"\nСоздание поля F_{{{p}}}^{{{n}}} = F_{{{field_size}}}...")
    
    # Для больших полей используем предопределенные многочлены
    irreducible_poly = None
    if p == 2:
        if n == 9:
            irreducible_poly = [1, 0, 0, 0, 0, 0, 0, 0, 0, 1]  # x^9 + 1
        elif n == 10:
            irreducible_poly = [1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1]  # x^10 + x^3 + 1
        elif n == 11:
            irreducible_poly = [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1]  # x^11 + 1
        elif n == 12:
            irreducible_poly = [1, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1]  # x^12 + x^6 + x^4 + 1
    
    if irreducible_poly is None:
        field = Galois(p, n)
    else:
        field = Galois(p, n, irreducible_poly)
    
    cipher = AffineCipher(field)
    
    print(f"\n✓ Аффинный шифр создан над полем F_{{{p}}}^{{{n}}}!")
    print(f"Размер поля: {field.size} элементов")
    print(f"Размер алфавита: {len(cipher.alphabet)} символов")
    print(f"Неприводимый многочлен: {field.poly_to_str(field.irreducible_poly)}")
    
    
    alpha, beta, alpha_inv = None, None, None
    
    while True:
        print(f"\n" + "="*60)
        print(f"АФФИННЫЙ ШИФР: F_{{{p}}}^{{{n}}} (алфавит: {len(cipher.alphabet)} символов)")
        print("="*60)
        
        print("\nВЫБЕРИТЕ ДЕЙСТВИЕ:")
        print("1. Установить ключи")
        print("2. Шифрование/расшифрование")
        print("3. Информация")
        print("0. Вернуться в главное меню")
        
        choice = input("\nВыбор: ")
        
        if choice == "1":
            while True:
                print(f"\n{'='*60}")
                print("УСТАНОВКА КЛЮЧЕЙ")
                print('='*60)
                print("1. Ввести ключи вручную")
                print("2. Сгенерировать случайные ключи")
                print("0. Назад")
                
                sub_choice = input("\nВыбор: ")
                
                if sub_choice == "1":
                    alpha, beta, alpha_inv = cipher.input_keys()
                    break
                
                elif sub_choice == "2":
                    alpha, beta, alpha_inv = cipher.generate_keys()
                    if alpha is None:
                        print("Не удалось сгенерировать ключи!")
                    break
                
                elif sub_choice == "0":
                    break
        
        elif choice == "2":
            if alpha is None or beta is None:
                print("Сначала установите ключи!")
                continue
            
            while True:
                print(f"\n{'='*60}")
                print("ШИФРОВАНИЕ И РАСШИФРОВАНИЕ")
                print('='*60)
                print("1. Зашифровать текст")
                print("2. Расшифровать текст")
                print("0. Назад")
                
                sub_choice = input("\nВыбор: ")
                
                if sub_choice == "1":
                    print("\nВВОД ТЕКСТА ДЛЯ ШИФРОВАНИЯ")
                    text = input("Введите открытый текст: ").strip()
                    if not text:
                        print("Текст не может быть пустым!")
                        continue
                    
                    encrypted = cipher.encrypt_text(text, alpha, beta)
                    
                    print(f"\n{'='*60}")
                    print("РЕЗУЛЬТАТ ШИФРОВАНИЯ")
                    print('='*60)
                    print(f"Открытый текст: '{text}'")
                    print(f"Шифртекст: '{encrypted}'")
                    
                    print("\nХотите сразу расшифровать для проверки?")
                    decrypt_now = input("(y/n): ")
                    if decrypt_now.lower() == 'y':
                        decrypted = cipher.decrypt_text(encrypted, alpha_inv, beta)
                        if text == decrypted:
                            print("✓ Проверка пройдена: расшифрованный текст совпадает с исходным!")
                        else:
                            print("✗ Ошибка: расшифрованный текст не совпадает с исходным!")
                    
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "2":
                    if alpha_inv is None or beta is None:
                        print("Сначала установите ключи!")
                        continue
                    
                    print("\nВВОД ТЕКСТА ДЛЯ РАСШИФРОВАНИЯ")
                    text = input("Введите шифртекст: ").strip()
                    if not text:
                        print("Текст не может быть пустым!")
                        continue
                    
                    decrypted = cipher.decrypt_text(text, alpha_inv, beta)
                    
                    print(f"\n{'='*60}")
                    print("РЕЗУЛЬТАТ РАСШИФРОВАНИЯ")
                    print('='*60)
                    print(f"Шифртекст: '{text}'")
                    print(f"Открытый текст: '{decrypted}'")
                    
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "0":
                    break
        
        elif choice == "3":
            while True:
                print(f"\n{'='*60}")
                print("ИНФОРМАЦИЯ")
                print('='*60)
                print("1. Информация о шифре")
                print("2. Показать полный алфавит")
                print("3. Показать все элементы поля")
                print("0. Назад")
                
                sub_choice = input("\nВыбор: ")
                
                if sub_choice == "1":
                    print(f"\n{'='*60}")
                    print(f"ИНФОРМАЦИЯ О ШИФРЕ")
                    print('='*60)
                    print(f"Поле: F_{{{p}}}^{{{n}}} = F_{{{field.size}}}")
                    print(f"Неприводимый многочлен: {field.poly_to_str(field.irreducible_poly)}")
                    print(f"Размер алфавита: {len(cipher.alphabet)} символов")
                    
                    
                    if alpha is not None:
                        print(f"\nТекущие ключи:")
                        print(f"α = {field.poly_to_str(alpha)}")
                        print(f"β = {field.poly_to_str(beta)}")
                        print(f"α⁻¹ = {field.poly_to_str(alpha_inv)}")
                    else:
                        print("\nКлючи не установлены!")
                    
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "2":
                    cipher.show_alphabet_complete()
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "3":
                    field.display_elements()
                    input("\nНажмите Enter для продолжения...")
                
                elif sub_choice == "0":
                    break
        
        elif choice == "0":
            break
        
        else:
            print("Неверный выбор!")
            input("\nНажмите Enter для продолжения...")

def main():
    """Главное меню"""
    print("="*70)
    print("ПРАКТИЧЕСКАЯ РАБОТА ПО КРИПТОГРАФИИ")
    print("ТЕМА: Построение криптографических операций в полях Галуа")
    print("="*70)
    
    while True:
        print("\n" + "="*70)
        print("ГЛАВНОЕ МЕНЮ")
        print("="*70)
        print("1. ИНСТРУМЕНТ ДЛЯ РАБОТЫ С ПОЛЯМИ ГАЛУА")
        print()
        print("2. АФФИННЫЙ ШИФР НАД ПОЛЕМ ГАЛУА")
        print()
        print("0. ВЫХОД ИЗ ПРОГРАММЫ")
        print("="*70)
        
        choice = input("\nВыберите раздел: ")
        
        if choice == "1":
            galois_field_tool()
        elif choice == "2":
            affine_cipher_tool()
        elif choice == "0":
            print("\n" + "="*70)
            print("ПРОГРАММА ЗАВЕРШЕНА")
            print("="*70)
            break
        else:
            print("Неверный выбор! Пожалуйста, выберите 1, 2 или 0.")
   

if __name__ == "__main__":
    main()
