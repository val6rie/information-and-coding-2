set -e
cd "$(dirname "$0")"
python3 src/task1.py --variant
python3 src/task1.py --mode 1 --matrix tests_data/matrix.txt --code-out tests_data/linear_small.json
python3 src/task1.py --mode 2 --file tests_data/linear_small.json --u 101 --error 010000
python3 src/task1.py --mode 3 --file tests_data/linear_small.json --y 111110
python3 src/task2.py --mode 3 --m 4 --t 2 --spectrum --code-out tests_data/bch_15.json
python3 src/task2.py --mode 3 --code-out tests_data/bch_s5.json
python3 src/task3.py --mode 1 --code tests_data/bch_s5.json --file tests_data/empty.txt -o tests_data/empty.json
python3 src/task3.py --mode 2 --code tests_data/bch_s5.json --file tests_data/empty.json -o tests_data/empty.out
cmp tests_data/empty.txt tests_data/empty.out
python3 src/task3.py --code tests_data/bch_s5.json --simulate 1000
echo 'Тесты успешно пройдены!'
