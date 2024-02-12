FROM python:3.10-slim

RUN pip3 install --upgrade pip

WORKDIR app/

COPY ./requirements.txt /app/requirements.txt

RUN apt-get -y update && apt-get -y install gcc && apt-get -y install g++ && apt-get install zlib1g-dev && apt-get -y install bedtools

RUN pip install -r requirements.txt

COPY . /app

EXPOSE 8000

ENTRYPOINT [ "python" ]

CMD [ "run.py" ]
